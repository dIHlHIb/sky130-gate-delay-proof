"""Replay any accepted HD arc, export its ngspice deck or run a numerical comparison."""
import argparse,json,re,subprocess,sys
from decimal import Decimal as D
from fractions import Fraction as F
from pathlib import Path
from bind import DATA,ROOT,RAILS,parse,demand,sha
from check import replay,ps
from spice import get_bins

def deck(raw,m,b):
    name,pins,dev,_=parse(raw)
    spec=m['spec']
    pin,edge=spec['arc'].split(':')
    fixed=RAILS.copy()
    for pair in filter(None,spec['side'].split(',')):
        x,value=pair.split('=')
        fixed[x]=int(value)
    nodes={k:'vdd' if v else '0' for k,v in fixed.items()}
    nodes.update({pin:'in',spec['out']:'out'})
    terminals=' '.join(nodes[k] for k in pins)
    # Use the bound lines directly, omitting comments. The supplied path never
    # becomes ngspice input. The only includes are the two pinned decks.
    cell='\n'.join(' '.join(line.split()) for line in raw.decode('ascii').splitlines()
                   if line.strip() and not line.startswith('*'))
    params=set()
    for kind in 'np':
        model=(DATA/(kind+'.spice')).read_bytes()
        demand(sha(model)==m['models'][kind],'model changed')
        params.update(re.findall(r'(sky130_fd_pr__\w+__\w+_slope1?)/sqrt',model.decode()))
    demand(len(params)==8,'shifts')
    shifts='\n'.join(f'.param {key}=0' for key in sorted(params))
    start,end=('0','1.8') if edge=='rise' else ('1.8','0')
    ramp=D(spec['slew'])*5/3
    stop=int(ramp+D(b)/3000000)+25
    return f"""HD {name}, schematic {sha(raw)}
.options scale=1u reltol=1e-7 vntol=1e-10 abstol=1e-16 method=gear maxord=2 gmin=1e-12
.temp 25
{shifts}
.include data/n.spice
.include data/p.spice
{cell}
Vdd vdd 0 1.8
Vsig in 0 pwl(0 {start} {ramp:f}p {end})
Xcell {terminals} {name}
Cext out 0 {spec['load']}f
.control
set measureprec=15
set numdgt=16
set width=220
op
showmod : lmin lmax wmin wmax
save v(in) v(out)
tran .025p {stop}p 0 .025p
meas tran t_i when v(in)=0.9 cross=1
meas tran t_o when v(out)=0.9 cross=1
let y0=v(out)[0]
print y0
quit
.endc
.end
""",dev

def evaluate(net,cert,export=None,run=True):
    a,b=replay(net,cert)
    raw=net.read_bytes()
    m=json.loads(cert.read_bytes().split(b'\n',1)[0])
    demand(m['netlist']==sha(raw),'schematic changed')
    text,dev=deck(raw,m,b)
    if export:
        with export.open('x') as f: f.write(text)
        print('Run from the package directory:',export)
    if not run: return
    cmd=['ngspice','-n','-b']
    proc=subprocess.run(cmd,input=text,text=True,stdout=subprocess.PIPE,cwd=ROOT,check=True)
    print(proc.stdout)
    demand(not re.search(r'(^|\s)(error|failed|aborted)\b',proc.stdout,re.I),'ngspice error')
    bins=get_bins(proc.stdout,dev)
    demand(bins==m['bins'],'ngspice selected '+str(bins))
    times=re.findall(r'^t_[io]\s*=\s*(\S+)',proc.stdout,re.M)
    tin,tout=[F(x)*10**12 for x in times]
    initial,=re.findall(r'^y0\s*=\s*(\S+)',proc.stdout,re.M)
    y0=F('1.8') if m['output_edge']=='fall' else F(0)
    demand(abs(F(initial)-y0)<F('1e-5'),'unexpected initial logic level')
    demand(abs(tin-F(m['spec']['slew'])*5/6)<F('1e-8'),'trigger mismatch')
    delay=tout-tin
    lo,hi=ps(a),ps(b,True)
    inside=F(lo)<=delay<=F(hi)
    print('ngspice ps',float(delay),'bins',bins,'inside displayed window',inside)
    return F(lo),F(hi),delay,bins,inside

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('netlist',type=Path)
    p.add_argument('certificate',type=Path)
    p.add_argument('--deck',type=Path,help='new deck file, runnable from the package directory')
    p.add_argument('--run',action='store_true',help='also run ngspice when exporting a deck')
    a=p.parse_args()
    result=evaluate(a.netlist,a.certificate,a.deck,a.run or not a.deck)
    return int(bool(result) and not result[-1])

if __name__=='__main__':
    try: sys.exit(main())
    except Exception as e:
        print('Comparison failed:',str(e) or type(e).__name__,file=sys.stderr)
        sys.exit(2)
