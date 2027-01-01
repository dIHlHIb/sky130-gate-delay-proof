"""Equal width increments on the same side of, then straddling, a card change."""
from pathlib import Path
import json
from bind import ROOT,DATA,demand
from bench import evaluate
from check import replay,ps
from fractions import Fraction as F
import os,sys
widths=(650997,650999,651001)
os.chdir(ROOT)
def study():
    mode=[arg for arg in sys.argv[1:] if arg!='--proof-only']
    demand(mode in ([],['fine'],['prepare']),'use width.py [fine] [--proof-only]')
    original=(DATA/'inv_1.spice').read_bytes()
    demand(original.count(b'650000u')==1,'N width')
    results=[]
    for nm in widths:
        raw=(f'* Modified inverter. N width is {nm/1000} nm.\n'.encode()+
             original.replace(b'650000u',f'{nm}u'.encode()))
        net=Path(f'demo/w{nm}.spice')
        if mode==['prepare']:
            with net.open('xb') as f: f.write(raw)
            continue
        demand(net.read_bytes()==raw,'unexpected netlist')
        cert=net.with_name(net.stem+'-fine.hd') if mode==['fine'] else net.with_suffix('.hd')
        h=json.loads(cert.read_bytes().split(b'\n',1)[0])
        demand(h['spec']==dict(arc='a:rise',corner='tt_025C_1v80',load='25.4232',
                               out='y',side='',slew='10'),'different experiment')
        if '--proof-only' in sys.argv:
            a,b=replay(net,cert)
            result=F(ps(a)),F(ps(b,True)),None,h['bins'],None
        else: result=evaluate(net,cert)
        results.append(result)
    if not results: return
    print('width_nm N_card lower_ps upper_ps ngspice_ps inside')
    for w,(a,b,d,bins,inside) in zip(widths,results,strict=True):
        print(w/1000,bins[0],f'{float(a):.6f}',f'{float(b):.6f}',
              f'{float(d):.9f}' if d is not None else '-',inside if d is not None else '-')
    spans=[]
    for (a,b,*_),(c,d,*_) in zip(results,results[1:]):
        spans.append((c-b,d-a))
        print('change in ps',float(c-b),float(d-a))
    (p,q),(r,s)=spans
    print('proved separated from control',max(r,-s)>max(abs(p),abs(q)))
    print('proved middle minimum',q<0<r)
if __name__=='__main__': study()
