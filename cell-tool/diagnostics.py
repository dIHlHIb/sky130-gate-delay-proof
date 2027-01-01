"""Exact tests against two simple load-independent corrections of schematic delay."""
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
import csv,sys

def test(path):
    rows=list(csv.DictReader(Path(path).open(),delimiter='\t'))
    offsets=defaultdict(list)
    ratios=defaultdict(list)
    by_load=defaultdict(dict)
    for row in rows:
        a,b,y=(F(row[k]) for k in ['lower_ps','upper_ps','liberty_ps'])
        key=(row['cell'],row['arc'])
        offsets[key].append((y-b,y-a))
        ratios[key].append((y/b,y/a))
        by_load[row['cell'],row['load_fF']][row['output_edge']]=(a,b,y)
    if len(rows)!=60 or len(offsets)!=20 or len(by_load)!=30:
        raise ValueError('unexpected grid')
    for name,group in [('delay offset (ps)',offsets),('multiplier',ratios)]:
        excluded=0
        for arc,choices in group.items():
            l=max(a for a,_ in choices)
            h=min(b for _,b in choices)
            if h<l: excluded+=1
            print(*arc,name,'incompatible' if h<l else 'possible',
                  'max lower',float(l),'min upper',float(h))
        print(name,'excluded for',excluded,'of',len(group),'arcs')
    for (name,load),pair in by_load.items():
        a,b,x=pair['rise']
        c,d,y=pair['fall']
        if (x>y and b<c) or (x<y and a>d):
            print('direction order reversal',name,load,'rise minus fall ps',
                  float(a-d),float(b-c),'vs table',float(x-y))
if __name__=='__main__':
    test(sys.argv[1] if len(sys.argv)>1 else Path(__file__).parent/'evidence'/'TABLE.tsv')
