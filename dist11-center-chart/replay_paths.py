import math
from pathlib import Path
from functools import lru_cache
import sys

I=bytes(range(24))
F=(1<<24)-1
def mul(p,q): return q.translate(p+bytes(232))
def parity(q): return sum(x>y for i,x in enumerate(q) for y in q[i+1:])%2
@lru_cache(None)
def inv(p): return bytes(sorted(range(24),key=p.__getitem__))
def effect(p,x):
    y=0
    while x:
        b=x&-x
        x^=b
        y|=1<<p[b.bit_length()-1]
    return y
def code(c):
    q=c>>16
    assert q.bit_count()==4
    if q&128:q^=255
    return 2*sum(math.comb(i,j) for j,i in enumerate((k for k in range(7) if q>>k&1),1))

M=[list(map(int,l.split())) for l in Path('model.txt').read_text().splitlines()[:36]]
assert len(M)==36 and all(len(x)==48 for x in M)
C=[bytes(x[:24]) for x in M]
E=[bytes(x[24:]) for x in M]
assert all(sorted(x)==list(I) for x in C+E)


import suffix_model as independent
assert all(bytes(x)==y for x,y in zip(independent.CP,C))
assert all(bytes(x)==y for x,y in zip(independent.EP,E))
from collections import Counter
seed=Counter()
pool=Counter()
found=set()
n=0
for line in Path(sys.argv[1]).read_text().splitlines():
    z=line.split()
    assert len(z)==43,(len(z),z[:8])
    kind,group,arm=z[:3]
    a,b,c,p,co=map(int,z[3:8])
    w=tuple(map(int,z[8:19]))
    pe=bytes(map(int,z[19:]))
    assert all(0<=i<36 for i in w) and sorted(pe)==list(I)
    assert a.bit_count()==b.bit_count()==8 and (a&b)==0 and c.bit_count()==4 and c&a==c
    ca,cb,cc,ep=a,b,c,I
    for m in w:
        ca,cb,cc,ep=effect(C[m],ca),effect(C[m],cb),effect(C[m],cc),mul(E[m],ep)
    frame={255:(24,35),65280:(18,29),16711680:()}[ca]
    for m in frame:
        ca,cb,cc,ep=effect(C[m],ca),effect(C[m],cb),effect(C[m],cc),mul(E[m],ep)
    assert ca==16711680 and cb in (255,65280) and cc&ca==cc
    assert co==code(cc) and co in (0,18,28,46,54,56) and pe==ep and parity(ep)==p
    if kind=='DISPATCH':
        assert arm=='pooled'
        key=(group,a,b,c,p,co,ep)
        assert key not in found
        found.add(key)
    else:
        assert kind=='SEED' and arm in ('base','pooled')
        (seed if arm=='base' else pool)[(group,a,b,c,p,co,w,ep)]+=1
    n+=1
assert n and seed==pool and found
assert all((group,a,b,c,p,co,ep) in found for group,a,b,c,p,co,w,ep in seed)
print('path_replay=OK seeds_per_arm=',sum(seed.values()),'dispatches=',len(found),'records=',n,sep='')
