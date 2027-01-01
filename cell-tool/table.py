"""Assemble measured rows and rederive geometry. Run batch.py check for a proof."""
from collections import defaultdict
from decimal import Decimal as D
from pathlib import Path
import argparse,csv,json,os
from bind import ROOT,demand,sha
from cases import rows
from check import geometry,ps
from spice import readlog

def log(path,token):
    out={}
    for line in path.read_text().splitlines():
        fields=line.split()
        demand(fields[0]==token,line)
        info=dict(f.split('=',1) for f in fields[3:])
        label=Path(info.pop('file')).stem
        demand(label not in out,'duplicate '+label)
        out[label]=((int(fields[1]),int(fields[2]),int(info['records'])),info)
    demand(len(out)==60,'incomplete batch')
    return out

def create(logs,output):
    demand('ngspice-47 ' in (logs/'version.txt').read_text(),'version')
    estimates=readlog(logs/'spice.log')
    generate=log(logs/'solve.log','PROPOSAL')
    replay=log(logs/'check.log','ACCEPT')
    alternate=log(logs/'alternate.log','ACCEPT') if (logs/'alternate.log').exists() else None
    records=[]
    for label,h,j,lib in rows():
        m=json.loads(h); s=m['spec']
        cell=m['cell'].split('__')[1]
        cert=Path('certs')/(label+'.hd')
        data=cert.read_bytes()
        lo,hi,left,right,count=geometry(data,h)
        pair=(lo,hi,count)
        demand(generate[label][0]==replay[label][0]==pair,'mismatch '+label)
        if alternate: demand(alternate[label][0]==pair,'arithmetic replay mismatch')
        a,b=D(ps(left)),D(ps(right,True))
        demand(a>0 and (b-a)*50<a,'display width')
        mid=(a+b)/2
        bins,(coarse,fine)=estimates[label]
        sv,ck=generate[label][1],replay[label][1]
        row=dict(cell=cell,arc=s['arc'].upper(),side=s['side'].upper() or '-',out=s['out'].upper(),
                 output_edge=m['output_edge'],corner=s['corner'],slew20_80_ps=s['slew'],
                 lib_column0=label[-1],load_fF=s['load'],status='PROVED',lower_ps=a,upper_ps=b,
                 width_ps=b-a,width_pct_of_lower=f'{(b-a)*100/a:.7f}',
                 ngspice_0p1_ps=f'{coarse:.9f}',ngspice_0p025_ps=f'{fine:.9f}',
                 coarse_inside='yes' if a<=coarse<=b else 'no',
                 fine_inside='yes' if a<=fine<=b else 'no',
                 liberty_ps=lib,lib_minus_upper_ps=D(lib)-b,lib_minus_lower_ps=D(lib)-a,
                 mid_minus_lib_pct_of_lib=f'{(mid-D(lib))*100/D(lib):.5f}',
                 instances=len(bins),bins=','.join(bins),steps=count,
                 solve_s=sv['seconds'],check_s=ck['seconds'],solve_peak_footprint_B=sv['footprint_B'],
                 check_peak_footprint_B=ck['footprint_B'],solve_peak_rss_B=sv['rss_B'],check_peak_rss_B=ck['rss_B'],
                 alternate_s=alternate[label][1]['seconds'] if alternate else '-',
                 alternate_peak_footprint_B=alternate[label][1]['footprint_B'] if alternate else '-',
                 alternate_peak_rss_B=alternate[label][1]['rss_B'] if alternate else '-',
                 dc_error_V=ck['dc_V'],min_schur_gap=ck['gap'],signal_min_V=ck['vmin'],signal_max_V=ck['vmax'],
                 certificate=str(cert),sha256=sha(data))
        records.append(row)
    demand(len(records)==len({r['certificate'] for r in records})==60,'case count')
    with output.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=records[0].keys(),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(records)
    return records

def stats(records):
    groups=defaultdict(list)
    for r in records: groups[r['cell']].append(r)
    print('cell cases max_width_pct solve_s check_s max_native_footprint_B fine_inside')
    for key,block in [*groups.items(),('all',records)]:
        print(key,len(block),max(D(r['width_pct_of_lower']) for r in block),
              f"{sum(D(r['solve_s']) for r in block):.3f}",f"{sum(D(r['check_s']) for r in block):.3f}",
              max(int(r[x+'_peak_footprint_B']) for x in ('solve','check') for r in block),
              sum(r['fine_inside']=='yes' for r in block))
    for k in ('lower_ps','width_ps','width_pct_of_lower','mid_minus_lib_pct_of_lib','dc_error_V','min_schur_gap','steps'):
        def value(r): return D(r[k])
        l=min(records,key=value);h=max(records,key=value)
        print(k,'min',l[k],l['certificate'],'max',h[k],h['certificate'])
    print('total steps',sum(r['steps'] for r in records))
    print('library above / below / inside',sum(r['lib_minus_upper_ps']>0 for r in records),
          sum(r['lib_minus_lower_ps']<0 for r in records),sum(r['lib_minus_upper_ps']<=0<=r['lib_minus_lower_ps'] for r in records))
    print('max abs step change ps',max(abs(D(r['ngspice_0p1_ps'])-D(r['ngspice_0p025_ps'])) for r in records))
    for r in records:
        if r['fine_inside']=='no':
            print('compare',r['certificate'],r['lower_ps'],r['upper_ps'],r['ngspice_0p025_ps'])

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--logs',type=Path,default=ROOT/'evidence')
    ap.add_argument('--output',type=Path,default=ROOT/'build'/'TABLE.tsv')
    args=ap.parse_args()
    logs,output=args.logs.resolve(),args.output.resolve()
    os.chdir(ROOT)
    output.parent.mkdir(exist_ok=True)
    stats(create(logs,output))
