"""Check a live reviewer transcript against the shipped bytes, grid and timing columns.
This is a supplement to the proof executable. Use replay.sh to run both.
"""
from pathlib import Path
from decimal import Decimal as D
import csv,sys,json
from bind import ROOT,demand,sha
from check import geometry,ps
from cases import rows
from table import log

def audit(transcript):
    review=log(transcript,'ACCEPT')
    with (ROOT/'evidence'/'TABLE.tsv').open() as f:
        table=list(csv.DictReader(f,delimiter='\t'))
    total=0
    for row,(name,h,j,lib) in zip(table,rows(),strict=True):
        path='certs/'+name+'.hd'
        data=(ROOT/path).read_bytes()
        demand(row['certificate']==path and row['sha256']==sha(data),name+' digest')
        lo,hi,a,b,n=geometry(data,h)
        demand((lo,hi,n)==review[name][0] and n==int(row['steps']),name+' trace')
        demand(row['status']=='PROVED' and row['lower_ps']==ps(a) and row['upper_ps']==ps(b,True),name+' window')
        lower,upper=D(row['lower_ps']),D(row['upper_ps'])
        demand(0<lower<=upper and (upper-lower)*50<lower,name+' width')
        demand(row['liberty_ps']==lib,name+' library')
        m=json.loads(h)
        s=m['spec']
        for k,v in [('cell',m['cell'].split('__')[-1]),('arc',s['arc'].upper()),
                    ('side',s['side'].upper() or '-'),('out',s['out'].upper()),
                    ('output_edge',m['output_edge']),('corner',s['corner']),
                    ('slew20_80_ps',s['slew']),('lib_column0',name[-1]),('load_fF',s['load']),
                    ('bins',','.join(m['bins']))]:
            demand(row[k]==v,name+' '+k)
        total+=n
    print(f'60 checked statements, {total} records, all published endpoints reproduce')

if __name__=='__main__':
    audit(Path(sys.argv[1]))
