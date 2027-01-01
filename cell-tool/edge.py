"""Differential test of full-deck size selection, including card-order sensitivity."""
import re,subprocess
from fractions import Fraction as F
from bind import DATA, ROOT, PR,select,demand,ranges
from spice import get_bins
import os

def boundaries():
    for key in 'np':
        edges={w for a,b,c,d in ranges(key).values() if a<=150<=b
               for w in (c,d) if 350<=w<=1200}
        for edge in sorted(edges):
            yield key,edge

def sample(swap):
    samples=[]
    circuit=['HD bin sweep','.options scale=1u','.temp 25','VDD vdd 0 1.8']
    for key in 'np':
        text=(DATA/(key+'.spice')).read_text()
        for par in sorted(set(re.findall(r'(sky130_fd_pr__\w+__\w+_slope1?)/sqrt',text))):
            circuit.append('.param '+par+'=0')
        path='data/'+key+'.spice'
        if swap:
            path='build/'+key+'-reverse.spice'
            pre,*blocks=text.split('.model ')
            blocks[-1],suffix=blocks[-1].split('.ends ')
            text='* Modified for local order test. Reversed all model declarations.\n'+pre+'.model '+'.model '.join(reversed(blocks))+'.ends '+suffix
            (ROOT/path).write_text(text)
        circuit.append('.include '+path)
    circuit.append('.subckt trial vdd gnd')
    for key,edge in boundaries():
        for shift in ('-1.5','-1.001','-.999','-.5','0','.5','.999','1.001','1.5'):
            w=F(edge)+F(shift)
            if w<359:
                try: select(key,w,150)
                except ValueError as e: demand('no model' in str(e),'lower range guard')
                else: raise ValueError('accepted below smallest model')
                continue
            x='x'+str(len(samples))
            which=next(k for k,v in PR.items() if v==key)
            v='vdd' if key=='p' else 'gnd'
            circuit.append(f'{x} {v} {v} {v} {v} {which} w={int(w*1000)}u l=150000u')
            samples.append((x,v,v,v,v,key,w,150))
        for at in (-1,1):
            if edge==360 and at==1: continue  # no lower model ends at 360
            try: select(key,F(edge+at),150)
            except ValueError as e: demand('tolerance ambiguity' in str(e),'tolerance guard')
            else: raise ValueError('did not refuse tolerance boundary')
    circuit+=['.ends','Xcell vdd 0 trial','.control','set width=220','op',
              'showmod : lmin lmax wmin wmax','quit','.endc','.end']
    result=subprocess.run(['ngspice','-n','-b'],text=True,input='\n'.join(circuit)+'\n',capture_output=True,check=True,timeout=12)
    bins=get_bins(result.stdout,samples)
    for sample,actual in zip(samples,bins,strict=True):
        *_,key,w,l=sample
        cards=select(key,w,l)
        expected=key+cards[0 if swap else -1]
        print('reverse' if swap else 'normal',key,float(w),','.join(cards),expected,actual)
        demand(expected==actual,'unexpected card')
    return len(samples)
if __name__=='__main__':
    os.chdir(ROOT)
    (ROOT/'build').mkdir(exist_ok=True)
    n=sample(False)+sample(True)
    print('PASS',n,'full-deck choices across',len(list(boundaries())),
          'edges and refusal of the tolerance boundaries')
