"""Compare a timing run with the replayed experiments. No tolerance or interpolation."""
from pathlib import Path
from fractions import Fraction as F
import argparse,csv,sys
from bind import ROOT,demand

KEY=['cell','arc','side','out','output_edge','corner','slew20_80_ps','load_fF']
def key(r):
    return tuple(F(r[k]) if k in ('slew20_80_ps','load_fF') else
                 tuple(sorted(r[k].lower().split(','))) if k=='side' else r[k].lower() for k in KEY)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('measurements',type=Path)
    parser.add_argument('--column',default='delay_ps')
    args=parser.parse_args()
    with (ROOT/'evidence'/'TABLE.tsv').open() as f:
        truth={key(r):r for r in csv.DictReader(f,delimiter='\t')}
    demand(len(truth)==60,'reference size')
    writer=csv.writer(sys.stdout,delimiter='\t',lineterminator='\n')
    writer.writerow(KEY+['delay_ps','lower_ps','upper_ps','location'])
    seen=set()
    outside=0
    with args.measurements.open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            k=key(r)
            demand(k in truth,'unknown experiment '+str(k))
            demand(k not in seen,'duplicate '+str(k))
            seen.add(k)
            t=truth[k]
            a,b=t['lower_ps'],t['upper_ps']
            d=F(r[args.column])
            where='below' if d<F(a) else 'above' if d>F(b) else 'inside'
            outside+=where!='inside'
            writer.writerow([t[x] for x in KEY]+[r[args.column],a,b,where])
    demand(seen,'no rows')
    print(len(seen),'matched,',outside,'outside the schematic windows',file=sys.stderr)
    return int(outside>0)

if __name__=='__main__':
    try: sys.exit(main())
    except Exception as exc:
        print('Invalid comparison:',exc,file=sys.stderr)
        sys.exit(2)
