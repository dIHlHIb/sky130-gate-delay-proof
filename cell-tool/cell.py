"""Produce and independently check a first-crossing certificate for a single HD arc."""
import argparse,os,tempfile,io
from contextlib import redirect_stdout
from pathlib import Path
from bind import bind,parse,CORNER,demand
from check import invoke,replay,safe

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('netlist',type=Path)
    p.add_argument('--corner',default=CORNER)
    p.add_argument('--arc',required=True,help='input pin and transition, e.g. A:rise')
    p.add_argument('--side',default='',help='comma-separated side pins, e.g. B=1,C=1')
    p.add_argument('--slew-ps',required=True,help='20 to 80 percent duration in ps')
    p.add_argument('--load-ff',required=True,help='output capacitor in fF')
    p.add_argument('--out',help='output pin (defaults to last pin)')
    p.add_argument('--cert',required=True,type=Path,help='new output file')
    a=p.parse_args()
    raw=a.netlist.read_bytes()
    out=a.out or parse(raw)[1][-1]
    h,job=bind(raw,a.corner,a.arc,a.side,a.slew_ps,a.load_ff,out)
    demand(not a.cert.exists(),'certificate path already exists')
    with tempfile.TemporaryDirectory(dir=a.cert.parent) as work:
        path=Path(work)/'proposal.hd'
        print(invoke('solve',h,job,path),flush=True)
        # Publish success only once the independently verified bytes are in place.
        result=io.StringIO()
        with redirect_stdout(result):
            replay(a.netlist,path,h)
        os.link(path,a.cert)
    print(result.getvalue(),end='')
    print('Certificate',a.cert)

if __name__=='__main__':
    safe(main)
