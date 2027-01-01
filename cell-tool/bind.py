"""Trusted front end. Translate only the described HD sublanguage.
Physical parameters are exact decimal rationals before outward binary conversion.
"""
from fractions import Fraction as F
from pathlib import Path
from functools import cache
import math, hashlib, re, json, struct

ROOT = Path(__file__).resolve().parent
DATA = ROOT/'data'
DIGEST = {'n':'3d706d50cf2e57175aea78bcf27e4ee07d9f750b154a4b06e6090531364a831b',
          'p':'f575eef5caea7f9638fa7e1b0078aedcf6d8513f5499b5bb79399186557881f2'}
PR = {'sky130_fd_pr__nfet_01v8':'n','sky130_fd_pr__pfet_01v8_hvt':'p'}
RAILS = dict(vgnd=0, vnb=0, vpb=1, vpwr=1)
NM = F('1e-9')
CORNER = 'tt_025C_1v80'
FIELDS = (ROOT/'bins.hpp').read_text().split('struct Bin { I ')[1].split(';')[0].split(',')

def demand(ok, message):
    if not ok:
        raise ValueError(message)

def sha(data):
    return hashlib.sha256(data).hexdigest()

def canonical(obj):
    return json.dumps(obj,sort_keys=True,separators=(',',':'))

def interval(q):
    x=float(q)
    a=math.nextafter(x,-math.inf) if x>q else x
    b=math.nextafter(x,math.inf) if x<q else x
    demand(F(a)<=q<=F(b),'rounding')
    return struct.unpack('<QQ',struct.pack('<dd',a,b))

@cache
def deck(t):
    raw=(DATA/(t+'.spice')).read_bytes()
    demand(sha(raw)==DIGEST[t],t+' model digest')
    text=raw.decode().lower()
    names=re.findall(r'^(?:\.param) +(\w+_slope_spectre) *= *0\.0', text,re.M)
    def nominal(m):
        demand(m[2] in names,'nonzero shift')
        return m[1]
    result={}
    for block in text.split('.model ')[1:]:
        tag=block.split()[0].split('.')[-1]
        block=re.sub(r'\{([-+0-9.e]+)\+(\w+_slope_spectre)\*[^}]+\}',nominal,block.split('.ends')[0])
        pairs=re.findall(r'(\w+)\s*=\s*([-+0-9.e]+)',block)
        demand(tag not in result and '{' not in block and
               len(pairs)==block.count('=')==len(dict(pairs)),'model syntax')
        result[tag]=dict(pairs)
    return result

LIMITS='lmin lmax wmin wmax'.split()
@cache
def ranges(t):
    return {n:tuple(F(p[k])/NM for k in LIMITS) for n,p in deck(t).items()}

def select(t,w,l):
    # ngspice 47, subcircuit models, NF=1. Do not guess at the 1 nm
    # tolerance boundary, which is sensitive to floating point parsing.
    options=[]
    for n,(a,b,c,d) in ranges(t).items():
        slack=min(l-a,b-l,w-c,d-w)
        demand(abs(slack+1)>F('0.000001'),f'{t} {w}x{l}: bin tolerance ambiguity at {n}')
        if slack>-1:
            options.append(n)
    demand(options,f'no model for {t} {w}x{l}')
    return options

@cache
def reduce_card(t,w,l):
    options=select(t,w,l)
    tag=options[-1]
    p={k:F(x) for k,x in deck(t)[tag].items()}
    flags=dict(level=54,version='4.5',binunit=2,mobmod=0,capmod=2,igcmod=0,igbmod=0,geomod=0,diomod=1,rdsmod=0,rbodymod=1,rgatemod=0,permod=1,acnqsmod=0,trnqsmod=0,tempmod=0,tnom=30,epsrox='3.9',xj='1.5e-7',ngate='1e23',ndep='1.7e17',nsd='1e20',w0=0,minv=0,vbm=-3,dvtp0=0,phin=0,cdsc=0,cdscb=0,ud=0,up=0,vtl=0,a1=0,b0=0,pvag=0,fprout=0,pdits=0,rdswmin=0,wr=1,xpart=0,rbpb=50,rbpd=50,rbps=50,rbdb=50,rbsb=50,gbmin='1e-12',xl=0,xw=0,ijthsfwd='0.1',kt1l=0,prt=0,tvoff=0,tvfbsdoff=0,dtox=0)
    for k in 'll wl lw ww lwl wwl llc wlc lwc wwc lwlc wwlc'.split():flags[k]=0
    flags.update({'lambda':0,'pditsd':0,'pditsl':0,'rsh':1,'b1':0,'dwc':0})
    sw='njs pbsws mjsws cjsws tcjsw tpbsw cgidl'.split()
    expect=('1.2928 .2 .0009 3.67354204e-11 1e-5 0 .5' if t=='n'
            else '1.2556 .7418 .26859 9.5078641e-11 0 .00014242 300')
    demand([p[k] for k in sw]==list(map(F,expect.split())),'sidewall data')
    demand(p['toxe']==p['toxm'] and p['cgso']==p['cgdo'] and p['cgdl']==p['cgsl'],'asymmetric overlap or oxide')
    for k,v in flags.items():
        demand(p[k]==F(v),f'{t}{tag}: unsupported {k}')
    demand(all(k not in p for k in 'vfb toxp jswgd ijthdfwd dwj ckappad njd cjswd cjswgd pbswgd mjswgd mjswd pbswd'.split()),'model extension')
    L=l*NM-2*p['lint']
    W=w*NM-2*p['wint']
    dims=dict(L=L,W=W,LC=l*NM-2*p['dlc'],WC=w*NM-2*p['dwc'],tox=p['toxe'])
    demand(min(dims.values())>0,'effective dimensions')
    values=[]
    for k in FIELDS:
        q=dims[k] if k in dims else p[k]+p.get('l'+k,0)/L+p.get('w'+k,0)/W+p.get('p'+k,0)/(L*W)
        if k=='agidl': demand((t=='n' and q==0) or t=='p','GIDL')
        values.extend(interval(q))
    return t+tag,values

def dimension(field,key):
    m=re.fullmatch(key+r'=([0-9]+(?:\.[0-9]+)?(?:e[+-]?[0-9]{1,2})?)u',field)
    demand(m,'expected '+key+' in published scaled u syntax')
    x=F(m[1])/1000
    demand(x*1000==int(x*1000) and 100<=x<=5000,'unsupported geometry')
    return x

def parse(raw):
    lines=[s.lower().split() for s in raw.decode('ascii').splitlines()
           if s.strip() and not s.startswith('*')]
    keyword,name,*pins=lines[0]
    demand(keyword=='.subckt' and re.fullmatch('sky130_fd_sc_hd__[a-z0-9_]+',name)
           and lines[-1]==['.ends'],'expected one HD .subckt ... .ends')
    demand(len(set(pins))==len(pins) and RAILS.keys()<=set(pins),'supply pins')
    dev=[]
    nodes=[]
    ids=set()
    for row in lines[1:-1]:
        demand(len(row)==8,'expected a four-pin device: '+' '.join(row))
        x,d,g,s,b,pr,w,l=row
        demand(re.fullmatch(r'x[0-9]+',x) and x not in ids,x+' instance name')
        ids.add(x)
        demand(pr in PR and b==('vnb' if PR[pr]=='n' else 'vpb'),x+' primitive or body contact')
        for u in (d,g,s):
            if u not in nodes: nodes.append(u)
        w,l=dimension(w,'w'),dimension(l,'l')
        demand(l==150 and 350<=w<=1200,x+' unsupported W or L')
        dev.append((x,d,g,s,b,PR[pr],w,l))
    demand(0<len(dev)<=12,'support 1..12 devices')
    for u in pins+nodes:
        demand(re.fullmatch('[a-z][a-z0-9_]*#?',u) and len(u)<=64,'node syntax '+u)
        # ngspice reads this name as global ground even inside a subcircuit.
        demand(u!='gnd','reserved node name gnd')
    return name,pins,dev,nodes

def number(s,scale,what):
    demand(isinstance(s,str) and re.fullmatch(r'[0-9]{1,5}(?:\.[0-9]{1,9})?',s),'bad '+what)
    x=F(s)*scale
    demand(0<x<=2000*scale and x==int(x),'range or precision of '+what)
    return int(x)

def bind(raw,corner,arc,side,slew,load,out):
    demand(corner==CORNER,'only tt_025C_1v80 is supported')
    name,pins,dev,nodes=parse(raw)
    pin,edge=arc.lower().split(':')
    out=out.lower()
    demand(edge in ('rise','fall'),'edge must be rise or fall')
    signal=set(pins)-RAILS.keys()
    demand(pin in signal and out in signal and pin!=out,'input/output pin')
    fixed={}
    for item in side.lower().split(',') if side else []:
        u,y=item.split('=')
        demand(u not in fixed and y in ('0','1'),'invalid side pin')
        fixed[u]=int(y)
    demand(fixed.keys()==signal-{pin,out},'give exactly the side pins '+str(sorted(signal-{pin,out})))
    demand(signal<=set(nodes),'unused pin')
    demand(all(d not in signal-{out} and s not in signal-{out} for _,d,g,s,*_ in dev),'input diffusion')
    unknown=[out]+[u for u in nodes if u not in pins]
    S=len(unknown)
    demand(S<=6,'support 1..6 signal states')
    # Rail propagation is only a Newton hint and determines the requested output edge.
    def logic(value):
        known={**RAILS,**fixed,pin:value}
        for _ in range(S+1):
            for x,d,g,s,b,t,w,l in dev:
                if known.get(g)!=(t=='n'): continue
                if s in known: d,s=s,d
                if d in known:
                    demand(s not in known or known[s]==known[d],'logic conflict '+x)
                    known[s]=known[d]
        demand(out in known,'cannot determine output direction')
        return known
    initial=logic(int(edge=='fall'))
    demand(initial[out]!=logic(int(edge=='rise'))[out],'unsensitized arc')
    nv=S+3*len(dev)
    ids={u:nv+1+y for u,y in {**RAILS,**fixed}.items()}
    ids.update({u:i for i,u in enumerate(unknown)})
    ids[pin]=nv
    bend=number(slew,5_000_000,'20-80 slew (ps)')
    demand(bend%2==0,'use micro-ps resolution for slew')
    cap=number(load,10**9,'load (fF)')
    data=[S,len(dev),bend,cap,int(edge=='rise'),1-initial[out]]
    data.extend(initial.get(u,0) for u in unknown)
    bins=[]
    for x,d,g,s,b,t,w,l in dev:
        free=[u for u in (d,g,s) if u in unknown]
        demand(len(set(free))==len(free),x+' duplicate unknown terminal')
        label,values=reduce_card(t,w,l)
        bins.append(label)
        data.extend([ids[d],ids[g],ids[s],ids[b],1 if t=='n' else -1,*values])
    spec=dict(corner=corner,arc=arc.lower(),side=','.join(f'{u}={fixed[u]}' for u in sorted(fixed)),
              slew=slew,load=load,out=out)
    job=' '.join(map(str,data))
    header=canonical(dict(format='HD1',netlist=sha(raw),models=DIGEST,bins=bins,
                          spec=spec,cell=name,signal=unknown,output_edge='rise' if not initial[out] else 'fall'))
    return header,job
