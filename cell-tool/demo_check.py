"""Compare the resized inverter at its new slew and load to a direct full-card run."""
from pathlib import Path
import subprocess,os,re
from fractions import Fraction as F
from bind import ROOT,DATA,parse,demand
from check import replay
from spice import get_bins

def main():
    os.chdir(ROOT)
    target=Path('demo/resized.spice')
    a,b=replay(target,Path('demo/resized.hd'))
    name,pins,dev,_=parse(target.read_bytes())
    shifts=set()
    for kind in ('n','p'):
        shifts.update(re.findall(r'(sky130_fd_pr__\w+__\w+_slope1?)/sqrt',(DATA/(kind+'.spice')).read_text()))
    params=''.join(f'.param {p}=0\n' for p in sorted(shifts))
    deck=f"""Resized inverter, full unmodified model order
.options scale=1u reltol=1e-7 vntol=1e-10 abstol=1e-16 method=gear maxord=2 gmin=1e-12
.temp 25
{params}.include data/n.spice
.include data/p.spice
.include demo/resized.spice
VDD vdd 0 1.8
Vinput in 0 pwl(0 0 30p 1.8)
Cout out 0 10f
Xcell in 0 0 vdd vdd out {name}
.control
set measureprec=15
op
showmod : lmin lmax wmin wmax
save v(in) v(out)
tran 0.025p 120p 0 0.025p
meas tran t_i when v(in)=0.9 cross=1
meas tran t_o when v(out)=0.9 cross=1
quit
.endc
.end
"""
    text=subprocess.run(['ngspice','-n','-b'],text=True,input=deck,capture_output=True,
                        timeout=12,check=True).stdout
    print(text)
    bins=get_bins(text,dev)
    demand(bins==['n89','p89'],'changed geometry selection')
    times=re.findall(r'^t_[io]\s*=\s*(\S+)',text,re.M)
    tin,tout=[F(x)*10**12 for x in times]
    demand(abs(tin-15)<F('1e-8'),'resized trigger')
    print('ngspice ps',float(tout-tin),'bins',bins,
          'inside window',a<=(tout-tin)*3000000<=b)
if __name__=='__main__':
    main()
