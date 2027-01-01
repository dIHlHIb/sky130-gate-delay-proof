"""Remove the new invariant, in a way that leaves the time grid and path unchanged."""
from pathlib import Path
import os,struct,tempfile,json
from bind import ROOT,DATA,demand
from check import replay
os.chdir(ROOT)
data=Path('certs/nand3_1-fall-2.hd').read_bytes()
head=data.split(b'\n')[0]
spec=json.loads(head)
s=len(spec['signal'])
n=s+3*len(spec['bins'])
size=8*(n+s+2)
offset=len(head)+1+8*(n+2)
tag=1<<50
marks=[i for i in range(offset,len(data),size) if struct.unpack_from('<q',data,i)[0]>=tag]
demand(len(marks)>1,'pair witness')
print('marked slabs',len(marks),'of',(len(data)-offset)//size)
with tempfile.TemporaryDirectory(dir='build') as root:
    bad=Path(root)/'changed.hd'
    for name,indices in [('early release',marks[1:]),('remove entirely',marks)]:
        buf=bytearray(data)
        for i in indices:
            tick,=struct.unpack_from('<q',buf,i)
            struct.pack_into('<q',buf,i,tick-tag)
        bad.write_bytes(buf)
        try: replay(DATA/'nand3_1.spice',bad)
        except ValueError as e:
            demand('NOT_PROVED' in str(e),'unexpected refusal')
            print(name,str(e).split(' seconds=')[0])
        else: print(name,'still verifies')
