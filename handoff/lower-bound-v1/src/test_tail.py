"""Small independent direct enumerations for the tail bounds."""
from fractions import Fraction as Q
from itertools import combinations,permutations
from collections import Counter,defaultdict
from math import factorial
from spectrum import geometry
from masks import moves,base
from verify import ROOT

def small_variance():
    # Use a nonseparable test array at n=6. Exhaust all 720 permutations.
    n=6
    E=list(combinations(range(n),2))
    m=len(E)
    pair={e:i for i,e in enumerate(E)}
    L=[[((11*i+2)*(5*j+1))%17-7 for j in range(n)] for i in range(n)]
    B=[[(i*j*7+i+5*j)%29-12 for j in range(m)] for i in range(m)]
    mat=[[Q(L[i][j])+Q(sum(B[e][f] for e,u in enumerate(E) if i in u
              for f,v in enumerate(E) if j in v),n-2) for j in range(n)] for i in range(n)]
    def val(p):
        return sum(L[i][j] for i,j in enumerate(p))+sum(
            B[e][pair[tuple(sorted((p[i],p[j])))]] for e,(i,j) in enumerate(E))
    def var(values):
        x=list(values)
        return Q(sum(v*v for v in x),len(x))-Q(sum(x),len(x))**2
    def lin(p):return sum(mat[i][j] for i,j in enumerate(p))
    vs=var(val(p) for p in permutations(range(n)))
    vl=var(lin(p) for p in permutations(range(n)))
    vh=var(val(p)-lin(p) for p in permutations(range(n)))
    assert vs==vl+vh and vh<=Q(sum(x*x for r in B for x in r),m-n)
    mu=Q(sum(map(sum,mat)),n*n)
    norm=sum((mat[i][j]-sum(mat[i])/n-sum(row[j] for row in mat)/n+mu)**2
             for i in range(n) for j in range(n))
    assert norm/(n-1)==vl
    def h(k,t):
        return (k-1)*h(k-2,0) if not t and k else (1 if k==0 else h(k,t-1)-h(k-2,t-1))
    for t in range(4):
        forbidden={(2*i,2*i+1) for i in range(t)}
        good=[p for p in permutations(range(n)) if all(
              tuple(sorted(p[i:i+2])) not in forbidden for i in range(0,n,2))]
        den=h(n,t)
        assert len(good)==den*factorial(3)*8
        for i,j in E:
            a=0 if (i,j) in forbidden else h(n-2,t-(i<2*t)-(j<2*t))
            for u,v in E:
                prob=Q(a,3*den) if u//2==v//2 else Q(den-a,12*den)
                hits=sum({p[u],p[v]}=={i,j} for p in good)
                assert Q(hits,len(good))==prob

def prefix():
    # Different representation: unordered target pairs are explicit keys.
    trans=geometry('W')[2]
    out=[]
    for size in [3,4,5]:
        cells=defaultdict(Counter)
        def visit(step,axiswidth,x,w):
            if step==size:
                cells[x][w]+=1
                return
            for m,f in enumerate(trans):
                if step>=2 and m<18:continue
                if axiswidth//3==m//9 and axiswidth>=m//3:continue
                visit(step+1,m//3,tuple(sorted(moves[m](v) for v in x)),tuple(f[i] for i in w))
        visit(0,-1,tuple(sorted(base)),(0,2,8))
        h=Counter()
        for c in cells.values():
            best=max(k+max(c[b,d,a],c[d,a,b]) for (a,b,d),k in c.items())
            h[sum(c.values()),best]+=1
        out.extend(f'{size} {s} {m} {k}' for (s,m),k in sorted(h.items()))
    assert out==(ROOT/'build/tail-small.txt').read_text().splitlines()

if __name__=='__main__':
    small_variance()
    prefix()
    print('Verified six-slot variance, matching probabilities and prefix histograms through length five.')
