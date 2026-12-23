"""Independent block decoding and direct scores, without a random generator."""
from itertools import permutations
from math import factorial
from replay_check import read_scores
from block_report import budget,unit
from test_extensions import target_orbit
from verify import ROOT

masks=sorted(target_orbit())
orders=list(permutations(range(3)))
splits=[i for i in range(256) if bin(i).count('1')==4]
def colour(r):
    h,r=divmod(r,6*70**3)
    j,r=divmod(r,70**3)
    c=[None]*24
    for a,p in enumerate(masks[h]):
        d,r=divmod(r,70**(2-a))
        slots=[i for i in range(24) if p>>i&1]
        for i,k in enumerate(slots):c[k]=orders[j][a]*2+(splits[d]>>i&1)
    assert sorted(c)==[i//4 for i in range(24)]
    return c
def wing(r):
    w=[None]*24
    w[0],w[2],w[8]=8,0,2
    free=[i for i,x in enumerate(w) if x is None]
    for j in free.copy():
        t,r=divmod(r,factorial(len(free)-1))
        w[j]=free.pop(t)
    assert not r and sorted(w)==list(range(24))
    return w
def shift(k):
    z=(k+1)*0x9e3779b97f4a7c15%2**64
    z=(z^(z>>30))*0xbf58476d1ce4e5b9%2**64
    z=(z^(z>>27))*0x94d049bb133111eb%2**64
    return z^(z>>31)
def assigned(g):
    z=sum(g)
    if not z:return [budget]+[0]*(len(g)-1)
    out=[];carry=0
    for x in g:
        n,carry=divmod(carry+x*budget,z)
        out.append(n)
    assert carry==0
    return out
def run():
    score=read_scores(integer=True)
    assert 4096*unit==budget
    for v in ([0]*4096,[0]*4095+[1],[i%17 for i in range(4096)]):
        y=assigned(v)
        assert sum(y)==budget and min(y)>=0
    text=(ROOT/'build/band-test.txt').read_text().splitlines()
    assert len(text)==8
    for row in text:
        _,a,b,s=row.split()
        c=[colour(64*((int(a)+shift(k))%(98784000//64))+k) for k in range(64)]
        w=[wing(64*((int(b)+shift(k+64))%(factorial(21)//64))+k) for k in range(64)]
        g=[max(0,-925000-score(x,y)) for y in c for x in w]
        assert sum(g)==int(s)
        t=assigned(g)
        assert sum(t)==budget and min(t)>=0
        print('checked',a,b,s,sum(t))
if __name__=='__main__':run()
