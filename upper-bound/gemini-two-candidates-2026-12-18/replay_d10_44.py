# Exact independent replay, with 8-bit chunk tables for wing inverse action.
import csv,hashlib,math,sys
from pathlib import Path
name=sys.argv[1]
r=next(r for r in csv.DictReader(open("many.tsv"),delimiter="\t") if r['id']==name)
A,B,C,P=map(lambda x:int(r[x]),('a','b','c','p'))
data=Path('model.txt').read_bytes()
assert hashlib.sha256(data).hexdigest()=='ff513cbd4bdffe550437f698229f88ece74374c4d3f764bcb0b71a09e5d9e769'
z=list(map(int,data.split()));assert len(z)==1728
cp=[z[48*m:48*m+24] for m in range(36)]
ep=[z[48*m+24:48*m+48] for m in range(36)]
ip=[[v.index(i) for i in range(24)] for v in ep]
sg=[sum(x>y for i,x in enumerate(e) for y in e[i+1:])%2 for e in ep]
def tabs(e):
 out=[]
 for j in range(3):
  t=[0]
  for v in e[8*j:8*j+8]:t += [a+(1<<v) for a in t]
  out.append(t)
 return out
T=list(map(tabs,cp));U=list(map(tabs,ip))
def apply(t,h):return t[0][h&255]|t[1][(h>>8)&255]|t[2][h>>16]
def cc(h):
 h=min(h,0xff0000^h)>>16
 return 2*sum(math.comb(i,j) for j,i in enumerate((i for i in range(8) if h>>i&1),1))
seen=set()
for row in csv.DictReader(open(f'{name}/{name}_k27_full4.tsv'),delimiter='\t'):
 w=list(map(int,row['word'].split())); assert 5<=len(w)<=10 and all(0<=m<27 for m in w)
 rot=row['rotation'];assert rot in ('none','24,35','18,29')
 wr=w+([] if rot=='none' else list(map(int,rot.split(','))))
 a,b,c,p=A,B,C,P
 for m in wr:a,b,c,p=apply(T[m],a),apply(T[m],b),apply(T[m],c),p^sg[m]
 assert a==0xff0000 and b in (0xff,0xff00) and p==0 and cc(c) in (0,18,28,46,54,56)
 h=4095
 for m in reversed(wr):h=apply(U[m],h)
 k=int(row['cut']);assert min(h,16777215^h)==k and k not in seen
 seen.add(k)
print('REPLAY_PASS',name,len(seen))

