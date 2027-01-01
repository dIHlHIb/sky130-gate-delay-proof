"""Replay from the original schematic, two pinned model files and the certificate."""
from pathlib import Path
from fractions import Fraction as F
from bind import ROOT,bind,demand,sha
import argparse,json,struct,subprocess,sys,math

UNIT=3000000

def build(name):
    target=ROOT/'build'/name
    sources=[ROOT/(name+'.cpp'),ROOT/'build.sh',*ROOT.glob('*.hpp')]
    if not target.exists() or any(p.stat().st_mtime_ns>target.stat().st_mtime_ns for p in sources):
        subprocess.run(['sh',str(ROOT/'build.sh'),name],check=True)
    return target

def invoke(name,header,problem,path):
    exe=build(name)
    cmd=[str(exe),'-',str(path.resolve())]
    result=subprocess.run(cmd,input=header+'\n'+problem+'\n',text=True,stdout=subprocess.PIPE)
    message=result.stdout.strip()
    demand(result.returncode==0 and message.startswith('ACCEPT ' if name=='check' else 'PROPOSAL '),
           name+': '+(message or f'exit {result.returncode}'))
    return message

def geometry(data,header):
    """Exact stop-time refinement. Use only after checking all tube inequalities."""
    m=json.loads(header)
    s=len(m['signal'])
    nv=s+3*len(m['bins'])
    start=len(header)+1
    demand(data[:start]==header.encode()+b'\n','wrong certificate statement')
    old,=struct.unpack_from('<d',data,start)
    lo,hi=struct.unpack_from('<qq',data,start+8*nv)
    rec=struct.Struct(f'<q{nv+s+1}d')
    d=1 if m['output_edge']=='rise' else -1
    mid=F(m['spec']['slew'])*2500000
    demand(mid.denominator==1,'ramp time')
    first=last=None
    left=n=0
    # D is the signed height above the threshold, positive after switching.
    # Locate the earliest possible zero of D+r, then a forced zero by D-r.
    for row in rec.iter_unpack(memoryview(data)[start+8*nv+16:]):
        right,new,r=row[0],row[1],row[1+nv]
        if right>=1<<50: right-=1<<50
        n+=1
        demand(right>left and r>0,'invalid slab')
        if F(max(d*old,d*new))+F(r)>=d*F(9,10):
            a,b=d*(F(old)-F(9,10)),d*(F(new)-F(9,10))
            def reach(target):
                if a>=target: return F(left)
                if b>=target: return left+(right-left)*(target-a)/(b-a)
            if first is None: first=reach(-F(r))
            if last is None: last=reach(F(r))
        old,left=new,right
    demand(first is not None and last is not None,'no hit')
    lower,upper=math.floor(first-mid),math.ceil(last-mid)
    demand(0<lo<=lower<=upper<=hi and (hi-lo)*50<lo,'timing claim')
    return lo,hi,lower,upper,n

def ps(ticks,upper=False):
    # 1 tick = 1/3 of a micro-ps.
    x=(ticks+2*upper)//3
    return f'{x//1000000}.{x%1000000:06d}'

def replay(netlist,cert,expected=None):
    demand(0<cert.stat().st_size<60000000,'invalid certificate size')
    data=cert.read_bytes()
    h=data[:8192].split(b'\n',1)[0].decode('ascii')
    spec=json.loads(h)['spec']
    header,problem=bind(netlist.read_bytes(),**spec)
    demand(h==header and (expected is None or expected==header),'statement mismatch')
    line=invoke('check',header,problem,cert)
    demand(sha(data)==sha(cert.read_bytes()),'certificate changed')
    lo,hi,a,b,count=geometry(data,h)
    demand(line.split()[1:3]==[str(lo),str(hi)] and 'records='+str(count) in line.split(),'replay inconsistent')
    demand(50*((b+2)//3-a//3)<a//3,'display width')
    m=json.loads(h)
    print(line)
    print(m['cell'],spec['corner'],spec['arc'],spec['side'],f"-> {spec['out']}:{m['output_edge']}",
          'slew_ps='+spec['slew'],'load_fF='+spec['load'],'bins='+','.join(m['bins']))
    print(f'PROVED [{ps(a)}, {ps(b,True)}] ps  sha256={sha(data)}')
    return a,b

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('netlist',type=Path)
    p.add_argument('certificate',type=Path)
    args=p.parse_args()
    replay(args.netlist,args.certificate)

def safe(main):
    try:
        main()
    except Exception as exc:
        print('NOT PROVED:',str(exc) or type(exc).__name__,file=sys.stderr)
        sys.exit(1)

if __name__=='__main__':
    safe(main)
