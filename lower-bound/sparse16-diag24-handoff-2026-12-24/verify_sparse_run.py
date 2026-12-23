from pathlib import Path
from itertools import permutations
from functools import lru_cache
from collections import Counter
import argparse,hashlib,re
s=Path("verify_odd13.py").read_text();exec(s[:s.index("raw={}")])
H=list(permutations(range(3)))
def allowed(a,m):return a//3!=m//9 or a<m//3
P=[]
for a in range(27):
 for b in range(27):
  if not allowed(a//3,b):continue
  if min(conj((a,b),h)for h in H)==(a,b):P.append((a,b,tuple(h for h in H if conj((a,b),h)==(a,b))))
assert len(P)==96
@lru_cache(None)
def count(rem,prev,S):
 if not rem:return 1
 n=0
 for m in range(27):
  if not allowed(prev,m)or any(conj((m,),H[h])[0]<m for h in S):continue
  n+=count(rem-1,m//3,tuple(h for h in S if conj((m,),H[h])[0]==m))
 return n
# P stores h permutations, DP use actual permutations directly
@lru_cache(None)
def ct(rem,prev,S):
 if not rem:return 1
 n=0
 for m in range(27):
  if not allowed(prev,m)or any(conj((m,),h)[0]<m for h in S):continue
  n+=ct(rem-1,m//3,tuple(h for h in S if conj((m,),h)[0]==m))
 return n
def cp(a,b):return bytes(b[i]for i in a)
def iv(p):
 q=bytearray(len(p))
 for i,j in enumerate(p):q[j]=i
 return bytes(q)
HH=[bytes(kg[h]+[24+i for i in wg[h]]+[48+i for i in cg[h]])for h in range(6)]
HI=[iv(p)for p in HH]
def canonical(p,w):
 a=min((cp(cp(HI[h],p),HH[h]),h)for h in range(6))
 pp,h=a;ww=''.join(chr(x+97)for x in conj(tuple(ord(x)-97 for x in w),hs[h]));assert replay(tuple(ord(x)-97 for x in ww))==pp
 return pp,ww
def parse_perm(s):return bytes(map(int,s.strip(',').split(',')))
ap=argparse.ArgumentParser()
ap.add_argument("--n",type=int,default=16);ap.add_argument("--logs",nargs="+",required=True);ap.add_argument("--matches",nargs="+",required=True);ap.add_argument("--arange",nargs=2,type=int,default=[0,96]);ap.add_argument("--brange",nargs=2,type=int,default=[0,96]);ap.add_argument("--output",default="verified_effects.tsv");ap.add_argument("--qfile",default=None);ap.add_argument("--hashparts",type=int,default=1)
ap.add_argument("--partial-hash-ok",action="store_true");args=ap.parse_args();n=args.n;E=[ct(n//2-2,b//3,T)for a,b,T in P]
assert len(args.logs)==len(args.matches) and (len(args.logs)==args.hashparts or args.partial_hash_ok and 0<len(args.logs)<args.hashparts)
qfile=args.qfile or f"sparse{n}-q.tsv";Q={parse_perm(l.split()[1]):l.split()[0]for l in open(qfile)}
sc=parse_perm(Path("sparse16-control.tsv").read_text().split()[1])if n==16 else None
A0,A1=args.arange;B0,B1=args.brange;glob=sum(E);aexp=sum(E[A0:A1]);bexp=sum(E[B0:B1])
ac=bc=0;ctotal=Counter();effect={};hashids=set()
for lg,mat in zip(args.logs,args.matches):
 rows={k:[]for k in ["BUILD","FILTER","BSPILL"]};shards=[];total=None;range_seen=False;hid=0;inject=0
 for l in open(lg):
  r=l.split()
  if not r:continue
  if r[0]=="RANGE":
   assert (int(r[2]),int(r[3]),int(r[5]),int(r[7]),int(r[8]),int(r[10]),int(r[12]))==(A0,A1,aexp,B0,B1,bexp,glob);range_seen=True
  if r[0]=="HASH_PART":hid=int(r[1]);assert int(r[3])==args.hashparts
  if r[0] in rows:
   k=r[0];a,b=int(r[1]),int(r[2]);q=int(r[r.index("Q")+1]);sel=int(r[r.index("SELECTED")+1])if "SELECTED"in r else q;num=int(r[r.index("ROWS")+1])if "ROWS"in r else 0
   assert q==sum(E[a:b])and 0<=sel<=q;rows[k].append((a,b,q,sel,num))
  if r[0]=="INJECT_CONTROL":inject+=1
  if r[0]=="SHARD":
   j=int(r[1]);A=int(r[r.index("A")+1]);B=int(r[r.index("B")+1]);p=int(r[r.index("PAIRS")+1]);t=int(r[r.index("TARGET")+1]);c=int(r[r.index("CONTROL")+1]);shards.append((j,A,B,p,t,c))
  if r[0]=="TOTAL":total=tuple(int(r[r.index(k)+1])for k in ["A_ROWS","B_ROWS","pairs","target","control"])
 assert range_seen and total is not None and hid not in hashids;hashids.add(hid)
 for k,rr in rows.items():
  x,y=(A0,A1)if k=="FILTER"else(B0,B1);assert rr and rr[0][0]==x and rr[-1][1]==y and all(a[1]==b[0]for a,b in zip(rr,rr[1:]))
 assert [r[3]for r in rows["BUILD"]]==[r[3]for r in rows["BSPILL"]]
 ac+=sum(r[3]for r in rows["FILTER"]);bc+=sum(r[3]for r in rows["BUILD"])
 assert sorted(s[0]for s in shards)==list(range(16))
 assert tuple(sum(s[i]for s in shards)for i in range(1,6))==total
 assert total[0]==sum(r[4]for r in rows["FILTER"])+inject and total[1]==sum(r[4]for r in rows["BSPILL"])
 got=Counter()
 for l in open(mat):
  k,w,p=l.split();p=parse_perm(p);moves=tuple(ord(x)-97 for x in w)
  assert len(w)==n and norm(moves) and replay(moves)==p
  assert (Q.get(p[:48])==k)or(k=="control" and n==16 and p[:48]==sc)
  if k=="target":
   e=eta(p);assert e>=0;key,ww=canonical(p,w);effect[key]=min(effect.get(key,(ww,e)),(ww,e));got[k]+=1
  else:got[k]+=1
 assert got["target"]==total[3] and got["control"]==total[4];ctotal.update(got)
 print("HASH",hid,"A",sum(r[3]for r in rows["FILTER"]),"B",sum(r[3]for r in rows["BUILD"]),"ROWS",total[:2],"PAIRS",total[2],"TARGET",got["target"],"CONTROL",got["control"],"MATCH_SHA256",hashlib.sha256(Path(mat).read_bytes()).hexdigest())
fullhash=hashids==set(range(args.hashparts))
assert hashids<=set(range(args.hashparts))
if fullhash:
 assert ac==aexp and bc==bexp
 if n==16:assert ctotal["control"]>0
else:
 assert args.partial_hash_ok and ac<=aexp and bc<=bexp
with open(args.output,"w")as f:
 for p,(w,e)in sorted(effect.items()):f.write(f"{n} {w} {e} "+",".join(map(str,p))+",\n")
print("COMPLETE_RANGES",args.arange,args.brange,"A",ac,"B",bc,"GLOBAL",glob,"RAW",dict(ctotal),"EFFECTS",len(effect),"FULL"if fullhash and(A0,A1,B0,B1)==(0,96,0,96)else"PARTIAL","HASH_IDS",sorted(hashids))
