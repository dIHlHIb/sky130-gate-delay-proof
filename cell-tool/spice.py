"""Independent numerical comparisons on the published full decks with ngspice 47."""
from pathlib import Path
from bind import ROOT,DATA,RAILS,parse,demand,ranges
from cases import rows
from fractions import Fraction as F
import os,re,sys,json
from decimal import Decimal as D

SIM=ROOT/'build'/'sim'
def source(label,h,lib):
    meta=json.loads(h)
    cell=meta['cell'].split('__')[1]
    name,pins,dev,_=parse((DATA/(cell+'.spice')).read_bytes())
    spec=meta['spec']
    pin,edge=spec['arc'].split(':')
    rails=RAILS.copy()
    for pair in filter(None,spec['side'].split(',')):
        u,l=pair.split('=')
        rails[u]=int(l)
    nets={k:'vdd' if v else '0' for k,v in rails.items()}
    nets.update({pin:'in',spec['out']:'out'})
    terminals=' '.join(nets[p] for p in pins)
    definitions=set()
    for k in 'np':
        definitions.update(re.findall(r'(sky130_fd_pr__\w+__\w+_slope1?)/sqrt',(DATA/(k+'.spice')).read_text()))
    demand(len(definitions)==8,'model shifts')
    defs=''.join('.param '+p+'=0\n' for p in sorted(definitions))
    inp='0 16.666666666666666667p 1.8' if edge=='rise' else '1.8 16.666666666666666667p 0'
    demand(spec['slew']=='10','fixed grid comparison only')
    return f"""HD {label}
.temp 25
.options scale=1u gmin=1e-12 reltol=1e-7 vntol=1e-10 abstol=1e-16 method=gear maxord=2
{defs}.include data/n.spice
.include data/p.spice
.include data/{cell}.spice
Vdd vdd 0 1.8
Vsig in 0 pwl(0 {inp})
Xcell {terminals} {name}
Cext out 0 {spec['load']}f
.end
"""

def generate(subset):
    SIM.mkdir(parents=True,exist_ok=True)
    cmds=['HD comparisons','.control','set numdgt=16','set measureprec=15','set width=220','set noaskquit']
    for label,h,j,lib in rows():
        if subset and label not in subset: continue
        p=SIM/(label+'.cir')
        p.write_text(source(label,h,lib))
        stop=int(1.45*float(lib)+35)
        cmds.extend([f'echo START {label}',f'source {p.relative_to(ROOT)}','op','showmod : lmin lmax wmin wmax',
                     'save v(in) v(out)'])
        for dt in ('.1','.025'):
            cmds.extend([f'tran {dt}p {stop}p 0 {dt}p','meas tran t_i when v(in)=0.9 cross=1',
                         'meas tran t_o when v(out)=0.9 cross=1','let y0=v(out)[0]','print y0','destroy all'])
        cmds.extend(['remcirc',f'echo STOP {label}'])
    cmds.extend(['quit','.endc','.end'])
    (SIM/'all.cir').write_text('\n'.join(cmds)+'\n')

def get_bins(section,dev):
    # Range rectangles identify cards in the full deck. Compare all four
    # numbers, assigning columns by actual hierarchical instance name.
    seen={}
    for g in section.split(' BSIM4v5 models ')[1:]:
        rows=[s.split() for s in g.splitlines() if s.split()][1:6]
        demand([r[0] for r in rows]==['model','lmin','lmax','wmin','wmax'],'showmod syntax')
        for name,*rect in list(zip(*rows,strict=True))[1:]:
            x=re.match(r'xcell\.(x[0-9]+):',name)[1]
            demand(x not in seen,'duplicate device')
            t,=[v[5] for v in dev if v[0]==x]
            dims=tuple(F(z)*10**9 for z in rect)
            n,=[n for n,r in ranges(t).items() if r==dims]
            seen[x]=t+n
    demand(len(seen)==len(dev),'device count')
    return [seen[v[0]] for v in dev]

def readlog(path):
    text=Path(path).read_text()
    demand(not re.search(r'(^|\s)(error|failed|aborted)\b',text,re.I),'ngspice error')
    out={}
    for label,h,j,lib in rows():
        meta=json.loads(h)
        start='START '+label+'\n'
        stop='STOP '+label+'\n'
        demand(text.count(start)==text.count(stop)==1,label+' log delimiters')
        section=text.split(start)[1].split(stop)[0]
        dev=parse((DATA/(meta['cell'].split('__')[1]+'.spice')).read_bytes())[2]
        bins=get_bins(section,dev)
        demand(bins==meta['bins'],label+' selected: '+str(bins))
        i_times=re.findall(r'^t_i\s*=\s*(\S+)',section,re.M)
        o_times=re.findall(r'^t_o\s*=\s*(\S+)',section,re.M)
        demand(all(abs(D(i)*10**12-D(25)/3)<D('1e-10') for i in i_times),'input time')
        times=[(D(o)-D(i))*10**12 for i,o in zip(i_times,o_times,strict=True)]
        initial=re.findall(r'^y0\s*=\s*(\S+)',section,re.M)
        demand(len(times)==len(initial)==2 and all(0<float(x)<20000 for x in times),'measurements '+label)
        expected=1.8 if meta['output_edge']=='fall' else 0.
        demand(all(abs(float(x)-expected)<1e-5 for x in initial),'wrong initial state '+label)
        out[label]=(bins,times)
    return out

if __name__=='__main__':
    os.chdir(ROOT)
    if sys.argv[1:] and sys.argv[1]=='parse':
        print(len(readlog('evidence/spice.log')),'paired comparisons and instance bin checks')
    else:
        generate(sys.argv[1:])
        os.execvp('ngspice',['ngspice','-n','-b','build/sim/all.cir'])
