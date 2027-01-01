"""Bound movement of the output past its *starting* rail before first contact.
Run after replay. Lower witnesses can only use endpoints earlier than the
proved lower hit time. Upper bounds cover whole linear tubes, inclusive.
"""
from fractions import Fraction as F
from pathlib import Path
import csv,json,struct,sys
from bind import ROOT,demand,sha
from check import UNIT

def extrema(row):
    data=(ROOT/row['certificate']).read_bytes()
    demand(sha(data)==row['sha256'],'unmatched file')
    head,body=data.split(b'\n',1)
    meta=json.loads(head)
    s=len(meta['signal'])
    n=s+3*len(meta['bins'])
    mid=F(meta['spec']['slew'])*2500000
    earliest=mid+F(row['lower_ps'])*UNIT
    sign=-1 if meta['output_edge']=='rise' else 1
    rail=0 if sign<0 else F(9,5)
    best=F(0)
    peak=F(0)
    tick=None
    old=struct.unpack_from('<d',body)[0]
    for rec in struct.iter_unpack(f'<q{n+s+1}d',body[8*n+16:]):
        right,v,r=rec[0]%(1<<50),rec[1],rec[1+n]
        q=F(sign*v)-sign*rail
        if right<earliest and q-F(r)>best:
            best,tick=q-F(r),right
        peak=max(peak,F(max(sign*old,sign*v))-sign*rail+F(r))
        old=v
    demand(best<=peak,'excursion order')
    return ('above VDD' if sign==1 else 'below GND',tick or '-',int(best*10**6),-((-peak*10**6)//1))

if __name__=='__main__':
    path=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'evidence'/'TABLE.tsv'
    with path.open() as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    demand(len(rows)==60,'wrong table')
    writer=csv.writer(sys.stdout,delimiter='\t',lineterminator='\n')
    writer.writerow(['certificate','direction','lower_witness_tick','peak_lower_uV','peak_upper_uV'])
    for row in rows: writer.writerow([row['certificate'],*extrema(row)])
