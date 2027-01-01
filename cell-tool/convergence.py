"""Follow up coarse-step discrepancies at two additional step limits."""
from decimal import Decimal as D
from bind import ROOT,demand
from pathlib import Path
from cases import rows
from spice import SIM,generate
import csv,os,re,sys

def misses():
    with open('evidence/TABLE.tsv') as f:
        return {Path(r['certificate']).stem:r for r in csv.DictReader(f,delimiter='\t')
                if not D(r['lower_ps'])<=D(r['ngspice_0p1_ps'])<=D(r['upper_ps'])}

if __name__=='__main__':
    os.chdir(ROOT)
    trials=misses()
    if len(sys.argv)==1:
        generate(trials)
        commands=(SIM/'all.cir').read_text()
        for old,new in (('.1p','.05p'),('.025p','.0125p')):
            commands=commands.replace(' '+old,' '+new)
        (SIM/'refine.cir').write_text(commands)
        os.execvp('ngspice',['ngspice','-n','-b','build/sim/refine.cir'])
    else:
        text=Path(sys.argv[1]).read_text()
        print('case lower_ps step_0.1 step_0.05 step_0.025 step_0.0125 upper_ps')
        for label,r in trials.items():
            block=text.split('START '+label+'\n')[1].split('STOP '+label+'\n')[0]
            i,o,k,p=[D(x) for x in re.findall(r'^t_[io]\s*=\s*(\S+)',block,re.M)]
            demand(max(abs(t*10**12-D(25)/3) for t in [i,k])<D('1e-10'),'trigger')
            print(label,r['lower_ps'],r['ngspice_0p1_ps'],f'{(o-i)*10**12:.9f}',r['ngspice_0p025_ps'],
                  f'{(p-k)*10**12:.9f}',r['upper_ps'])
