"""Check the global pointwise estimate and a counterexample to cyclic invariance."""
from block_test import masks,orders,splits,colour,wing,shift
from block_report import budget as B,R,unit
from spectrum import pieces,geometry
from verify import ROOT,ALPHABET
from itertools import combinations,combinations_with_replacement
from math import factorial
from replay_check import read_scores

def ranks(c,w):
    seen=[sum(1<<i for i,y in enumerate(c) if y//2==j) for j in range(3)]
    order=tuple(sorted(range(3),key=seen.__getitem__))
    z=masks.index(tuple(sorted(seen)))*6+orders.index(order)
    for k in order:
        b=[v%2 for v in c if v//2==k]
        z=70*z+splits.index(sum(a<<i for i,a in enumerate(b)))
    f=[i for i in range(24) if i not in (0,2,8)]
    v=0
    for i in f.copy():
        j=f.index(w[i])
        v+=factorial(len(f)-1)*j
        f.pop(j)
    assert colour(z)==c and wing(v)==w
    return z,v

def group(r,n,offset,fn):
    k=r//64-shift(offset+r%64)
    return [fn(64*((k+shift(offset+i))%(n//64))+i) for i in range(64)]

def main():
    src=iter((ROOT/'build/score-input.txt').read_text().splitlines())
    tables=[]
    for kind in ('W','CC','WW','CW'):
        t,h,k=next(src).split()
        assert t==kind
        cols=[list(map(int,next(src).split())) for i in range(int(h))]
        assert all(len(c)==int(k) for c in cols)
        tables.append(list(zip(*cols)))
    print(*(sum(map(min,s)) for s in tables))
    W,CC,WW,CW=tables
    cp=list(combinations_with_replacement(range(6),2))
    wp=list(combinations(range(24),2))
    score=read_scores(integer=True)
    shift_word='udnfmrforhtqthshlosptofgr{kaqswgxco'
    moves=[ALPHABET.index(l) for l in shift_word]
    assert len(moves)==35 and all(i//9!=j//9 or i//3<j//3 for i,j in zip(moves,moves[1:]))
    def push(t,turns):
        _,init,p,_=geometry(t)
        a=[v[0] for v in init]
        for m in turns:
            old=a.copy()
            for i,j in enumerate(p[m]):a[j]=old[i]
        return a
    weights=[]
    for j in range(3):
        w,c=[push(t,moves) for t in 'WC']
        assert (w[2],w[8],w[0])==(0,2,8)
        C=sum(CC[i][cp.index(tuple(sorted((c[u],c[v]))))] for i,(u,v) in enumerate(wp))
        V=sum(WW[i][wp.index(tuple(sorted((w[u],w[v]))))] for i,(u,v) in enumerate(wp))
        V+=sum(W[i][a] for i,a in enumerate(w))
        M=sum(CW[i*24+k][c[i]*24+w[k]] for i in range(24) for k in range(24))
        assert (925000+C)//10000+V//10000+M//10000<=-3
        assert C+V+M==score(w,c)
        z,v=ranks(c,w)
        block_c=group(z,98784000,0,colour)
        block_w=group(v,factorial(21),64,wing)
        den=sum(max(0,-925000-score(a,b)) for a in block_w for b in block_c)
        p=R+((B*R+den-1)//den)*(-925000-C-V-M)
        print('axis',j,''.join(ALPHABET[m] for m in moves),C,V,M,den,p)
        weights.append(p)
        moves=[(m+9)%27 for m in moves]
    assert len(set(weights))>1 and sum(weights)>3*R*unit
    print('orbit_mean_floor_1e6',sum(weights)*10**6//(3*R*unit))
if __name__=='__main__':main()
