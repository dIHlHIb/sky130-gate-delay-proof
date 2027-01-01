"""Single-process batch runner. cd to public/ first. Job files are overwritten."""
from pathlib import Path
import os,sys
from cases import rows
from bind import ROOT,demand

def main():
    os.chdir(ROOT)
    mode,*selected=sys.argv[1:]
    demand(mode in ('check','solve','alternate'),'mode')
    program=str(ROOT/'build'/mode)
    Path('certs').mkdir(exist_ok=True)
    jobs=Path('build/jobs')
    jobs.mkdir(parents=True,exist_ok=True)
    args=[program]
    ids=[]
    for label,header,body,lib in rows():
        if selected and label not in selected: continue
        ids.append(label)
        job=jobs/(label+'.txt')
        job.write_text(header+'\n'+body+'\n')
        args.extend((str(job),'certs/'+label+'.hd'))
    demand(ids and (not selected or set(ids)==set(selected)),'case selection')
    os.execv(program,args)

if __name__=='__main__':
    main()
