"""Integer stratification of normal words by a three-wing bridge."""
from bisect import bisect_right
from itertools import permutations
from random import Random
from masks import moves,base
from spectrum import geometry
from test_extensions import target_orbit
from verify import baseline,ROOT

CUT=18
def steps(n,trans,start,last,back):
    # Counts by last letter class, using all three inverse angles.
    v=[[0]*n for _ in range(9)]
    seed=[int(i==start) for i in range(n)]
    for depth in range(1,last+1):
        sums=list(map(sum,zip(*v))) if depth>1 else seed
        w=[]
        for b in range(9):
            f=b//3*3
            skip=v[f:b+1] if back else v[b:f+3]
            ok=[x-sum(t) for x,t in zip(sums,zip(*skip))]
            a,c,d=trans[3*b:3*b+3]
            w.append([ok[i]+ok[j]+ok[k] for i,j,k in zip(a,c,d)])
        assert sum(map(sum,w))==baseline(depth)[depth]
        v=w
        yield v

def plan(triple,offset=0):
    if triple:
        pts=list(permutations(range(24),3))
        idx={p:i for i,p in enumerate(pts)}
        perm=geometry('W')[2]
        trans=[[idx[f[i],f[j],f[k]] for i,j,k in pts] for f in perm]
        start=idx[0,2,8]
        end=idx[2,8,0]
    else:
        pts=[()]
        trans=[[0]]*27
        start=end=0
    n=len(pts)
    print(n,start,end)
    for row in trans:print(*row)
    early=[]
    for d,v in enumerate(steps(n,trans,start,CUT,False),1):
        if d<CUT:
            for b,col in enumerate(v):
                if col[end]:early.append((d,end,b,col[end],1))
    left=v
    right=[[0]*n for _ in range(9)]
    exact={int(t[1]):int(t[t.index('count_each')+1]) for line in
           (ROOT/'data/spectrum.txt').read_text().splitlines() if (t:=line.split())[0]=='triple'}
    for t,w in enumerate(steps(n,trans,end,35-CUT,True),1):
        for b,col in enumerate(w):
            right[b]=[x+y for x,y in zip(right[b],col)]
        if t+CUT<34:continue
        events=early.copy()
        for i,z in enumerate(zip(*right)):
            for b in range(9):
                suffix=int(i==end)+sum(z)-sum(z[b//3*3:b+1])
                if left[b][i] and suffix:events.append((CUT,i,b,left[b][i],suffix))
        cdf=[]
        total=0
        for _,_,_,u,r in events:
            total+=u*r
            cdf.append(total)
        d=CUT+t
        assert total==(exact[d] if triple else sum(baseline(d))-1)
        # The empty word hits neither target. All triple words included.
        for run in range(512):
            seed=1000000*int(triple)+d*10000+run+offset
            rng=Random(seed)
            k,i,b,u,r=events[bisect_right(cdf,rng.randrange(total))]
            print(d,run,seed,k,i,b,u,r)

if __name__=='__main__':
    print(*sorted(base)[:2])
    for s in sorted(target_orbit()):print(*s[:2])
    for f in moves:print(*(f(1<<i) for i in range(24)))
    import sys
    offset=int(sys.argv[1]) if len(sys.argv)>1 else 0
    plan(False,offset)
    plan(True,offset)
