import argparse
import csv
import os
from pathlib import Path
import subprocess
import sys
from time import monotonic

p=argparse.ArgumentParser()
p.add_argument('table',type=Path)
p.add_argument('--out',type=Path,default=Path('results'))
p.add_argument('--inputs',type=Path,default=Path('frozen12.txt'))
p.add_argument('--seconds',type=int,default=600)
p.add_argument('--per-group',type=int,default=110)
args=p.parse_args()
assert 1<=args.seconds<=600 and 1<=args.per_group<=args.seconds
root=Path(__file__).resolve().parent
table=args.table.resolve()
inp=args.inputs.resolve().read_text().splitlines()
out=args.out.resolve()
out.mkdir(parents=True,exist_ok=False)
start=monotonic()
counts={k:0 for k in ('base_PASS','pooled_PASS','base_LIMIT','pooled_LIMIT','base_INCOMPLETE','pooled_INCOMPLETE')}
assert len({l.split()[0] for l in inp})==len(inp)
with (out/'statuses.tsv').open('w') as stream:
    w=csv.writer(stream,delimiter='\t')
    w.writerow(['id','sub11','base','pooled','wall_solver_s','wall_replay_s','replay','state'])
    stream.flush()
    for l in inp:
        name,*_,n=l.split()
        assert name.replace('-','').isalnum()
        remaining=start+args.seconds-monotonic()
        if remaining<=0.5:
            w.writerow([name,n,'UNRUN','UNRUN',0,0,'UNRUN','BATCH_LIMIT'])
            stream.flush()
            continue
        work=out/name
        work.mkdir()
        for link in ('masks','model.txt'):
            (work/link).symlink_to(root/link)
        (work/'input.txt').write_text(l+'\n')
        t=monotonic()
        status='DONE'
        with (work/'solver.log').open('w') as log:
            try:
                r=subprocess.run([str(root/'center_dispatch'),str(table),'input.txt','32'],cwd=work,stdout=log,stderr=subprocess.STDOUT,timeout=max(.25,min(remaining,args.per_group)))
                if r.returncode:status='ERROR_EXIT_'+str(r.returncode)
            except subprocess.TimeoutExpired:
                status='TIMEOUT'
        elapsed=monotonic()-t
        arm={}
        for line in (work/'solver.log').read_text().splitlines():
            s=line.split()
            if len(s)>5 and s[:2]==[name,'ATTEMPT']:arm[s[2]]=s[3]
        replay='UNRUN'
        t=monotonic()
        left=start+args.seconds-t
        if status=='DONE' and set(arm)=={'base','pooled'} and left>0.25:
            with (work/'replay.log').open('w') as log:
                try:
                    r=subprocess.run([sys.executable,str(root/'replay_paths.py'),'path_witnesses.tsv'],cwd=work,stdout=log,stderr=subprocess.STDOUT,timeout=left)
                    replay='PASS' if r.returncode==0 else 'FAIL'
                except subprocess.TimeoutExpired:
                    replay='TIMEOUT'
        elif status=='DONE':
            status='INCOMPLETE_RUN'
        if replay=='PASS':
            for k,v in arm.items():
                if k+'_'+v in counts: counts[k+'_'+v]+=1
        for link in ('masks','model.txt'):(work/link).unlink()
        w.writerow([name,n,arm.get('base','UNRESOLVED'),arm.get('pooled','UNRESOLVED'),f'{elapsed:.3f}',f'{monotonic()-t:.3f}',replay,status])
        stream.flush()
print(counts)
print('wall_s',round(monotonic()-start,3))
