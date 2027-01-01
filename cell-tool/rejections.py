"""Refuse forged statements, under-sized boxes and damaged witness streams."""
import json,os,struct,tempfile
from pathlib import Path
from bind import ROOT,DATA,bind,sha,demand,CORNER
from check import replay,build

def test():
    os.chdir(ROOT)
    build('check')
    src=DATA/'inv_1.spice'
    data=Path('certs/inv_1-rise-2.hd').read_bytes()
    head,content=data.split(b'\n',1)
    m=json.loads(head)
    fixed=len(head)+1
    nv=len(m['signal'])+3*len(m['bins'])
    claim=fixed+nv*8
    lo,hi=struct.unpack_from('<qq',data,claim)
    first=claim+16
    size=(2+len(m['signal'])+nv)*8
    def replace(at,fmt,*values):
        b=bytearray(data)
        struct.pack_into('<'+fmt,b,at,*values)
        return bytes(b)
    def reject(label,buf,reason,net=src):
        trial.write_bytes(buf)
        try: replay(net,trial)
        except Exception as exc:
            demand(reason in str(exc),f'{label}: wrong rejection, {exc}')
            print(label,sha(buf)[:16],reason)
        else: raise RuntimeError('false acceptance '+label)
    with tempfile.TemporaryDirectory(dir='build') as folder:
        trial=Path(folder)/'mutant.hd'
        reject('wrong-card',data.replace(b'n98',b'n89',1),'statement mismatch')
        reject('modified-cell',data,'statement mismatch',Path('demo/resized.spice'))
        reject('zero-delay',replace(claim,'qq',0,0),'claim range')
        reject('positive-false-delay',replace(claim,'qq',lo+3000000,hi+3000000),'false timing window')
        reject('unjustified-DC',replace(fixed,'d',1.79),'DC image')
        reject('nan',replace(first+8,'d',float('nan')),'reference range')
        reject('jump-time',replace(first,'q',50000001),'bad times')
        reject('no-handoff',replace(first+8+8*nv,'d',1e-12),'signal handoff')
        reject('small-body',replace(first+size-8,'d',1e-6),'body escape')
        reject('step-with-different-output',replace(first+8,'d',1.81),'escape')
        reject('short',data[:-1],'short record')
        reject('incomplete',data[:-size],'no complete crossing')
        reject('trailing',data+b'0','extra bytes')
        reject('early-ellipse',replace(first,'q',(1<<50)+struct.unpack_from('<q',data,first)[0]),'pair not applicable')
        # Make a valid new header for a different experiment, retain the old dynamics.
        spec=m['spec'].copy()
        spec['load']='15'
        h,_=bind(src.read_bytes(),**spec)
        reject('rebound-load',h.encode()+b'\n'+content,'escape')
        spec=m['spec'].copy()
        spec['slew']='11'
        h,_=bind(src.read_bytes(),**spec)
        reject('rebound-ramp',h.encode()+b'\n'+content,'escape')
    def refuse(label,raw,reason,**updates):
        try: bind(raw,**{**m['spec'],**updates})
        except ValueError as e:
            demand(reason in str(e),label+': '+str(e))
            print(label,reason)
        else: raise RuntimeError('accepted unsupported input '+label)
    raw=src.read_bytes()
    refuse('other-corner',raw,'only tt',corner='ff')
    refuse('exactly-at-tolerance',raw.replace(b'650000u',b'651000u'),'bin tolerance ambiguity')
    refuse('extra-device',raw.replace(b'.ends',b'R1 Y VGND 1k\n.ends'),'four-pin device')
    refuse('wrong-contact',raw.replace(b'Y VNB ',b'Y VPB '),'body contact')
    refuse('no-side', (DATA/'nand2_1.spice').read_bytes(),'side pins')
    refuse('blocked-arc', (DATA/'nand2_1.spice').read_bytes(),'unsensitized',side='B=0')
    refuse('global-ground-name',(DATA/'nand2_1.spice').read_bytes().replace(b'a_113_47#',b'gnd'),'reserved node name',side='B=1')
    print('PASS 16 bad certificates and 7 unsupported inputs')

if __name__=='__main__':
    test()
