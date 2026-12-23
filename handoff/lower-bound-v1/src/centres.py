"""Exact opposite-centre projection, using the axis normal form alone."""
from itertools import product, permutations, combinations
from math import comb
from verify import N, baseline

P = [p for p in product((-3,-1,1,3),repeat=3) if sum(abs(x)==3 for x in p)==1]
M = comb(24,8)

def bitset(indices):
    return sum(1<<i for i in indices)

def mapping(f):
    # Look up the image of two 12-bit halves independently.
    bits = [1<<P.index(f(*p)) for p in P]
    def table(v):
        out=[0]
        for b in v:
            out += [x|b for x in out]
        return out
    lo,hi=table(bits[:12]),table(bits[12:])
    return lambda x: lo[x&4095]|hi[x>>12]

def quarter(width,power):
    def act(x,y,z):
        if z>=5-2*width:
            for _ in range(power):
                x,y=-y,x
        return x,y,z
    return mapping(act)

def main():
    H=[mapping(lambda *p: tuple(a*p[i] for a,i in zip(sign,r)))
       for r in permutations(range(3)) if r[2]==2
       for sign in product((-1,1),repeat=3)]
    index={}
    reps=[]
    weights=[]
    for inds in combinations(range(24),8):
        x=bitset(inds)
        if x in index: continue
        orbit={f(x) for f in H}
        for y in orbit: index[y]=len(reps)
        reps.append(x)
        weights.append(len(orbit))
    assert len(index)==M
    print('orbits with distinguished axis',len(reps))
    def rows(funcs):
        return [tuple(index[f(x)] for f in funcs) for x in reps]
    swaps=rows([mapping(lambda x,y,z:(z,y,x)),mapping(lambda x,y,z:(x,z,y))])
    moves=rows([quarter(i,k) for i in (1,2,3) for k in (1,2,3)])
    start={bitset(i for i,p in enumerate(P) if abs(p[a])==3) for a in range(3)}
    init=[int(x in start) for x in reps]
    zero=[0]*len(reps)
    def A(v):
        return [sum(v[i] for i in row) for row in moves]
    def shells(v):
        w=A(v)
        b=[(x-9*y-2*z)//2 for x,y,z in zip(A(w),v,w)]
        c=[(x-6*y-4*z)//3 for x,y,z in zip(A(b),w,b)]
        return w,b,c
    def add(x,y):
        return [i+j for i,j in zip(x,y)]
    totals=init
    queue=list(shells(init))
    reference=baseline(35)
    for d in range(1,36):
        last=queue.pop(0)
        other=[last[i]+last[j] for i,j in swaps]
        totals=add(totals,add(last,other))
        assert sum(x*y for x,y in zip(weights,totals))==3*sum(reference[:d+1])
        if d>=34:
            i=min(range(len(reps)),key=totals.__getitem__)
            print('radius',d,'minimum',totals[i],'ratio',M*totals[i]/(3*N))
            print('representative',[p for j,p in enumerate(P) if reps[i]>>j&1])
            if d==35: assert M*totals[i]>3*N
        queue=[add(x,y) for x,y in zip(queue+[zero],shells(other))]
if __name__=='__main__':
    if not __debug__: raise SystemExit('Remove -O to enable checks')
    main()
