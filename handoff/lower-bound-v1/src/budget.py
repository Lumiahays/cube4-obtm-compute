"""Necessary size of any extra local blacklist. Only 36 counts are needed
for the global obstruction. The orbit version reuses the saved minimum.
"""
from fractions import Fraction
from renewal import N,M,ROOT,first_bad,baseline

def context(c):
    # Potential extensions by the maximal width on a fixed axis, or
    # prepends by its minimal width. At most h[i] fail for a new reason.
    h=first_bad(c)
    upper=[1]
    lower=[1]
    for i in range(1,len(c)):
        lo=max(0,c[i]-3*upper[-1])
        hi=min(c[i],c[i]-3*lower[-1]+h[i])
        assert 0<=lo<=hi
        lower.append(lo)
        upper.append(hi)
    return upper

def compute():
    c=[int(s.split()[1]) for s in (ROOT/'data/depth8.txt').read_text().splitlines()]
    assert len(c)==36 and c[0]==1
    u=context(c)
    assert u[:3]==[1,24,495]
    costs=[sum(u[a]*u[b] for a in range(36-i) for b in range(36-i-a))
           for i in range(36)]
    assert all(x>y for x,y in zip(costs,costs[1:])) and costs[-1]==1
    print('context',*u)
    need=sum(c)-N
    print('global gap',need)
    f=(ROOT/'data/triple.txt').read_text().splitlines()
    t=min(int(cols[2]) for row in f if (cols:=row.split())[:2]==['minimum','35'])
    projected=Fraction(t*16**22*M,6)+sum(c)-sum(baseline(35))-N
    print('marginal gap',projected)
    assert 0<projected<need
    print('length cost global marginal')
    for i in range(8,36):
        cost=costs[i]
        g=need//cost+1
        p=projected//cost+1
        for gap,count in [(need,g),(projected,p)]:
            assert (count-1)*cost<=gap<count*cost
        if i==9:assert (g,p)==(12555513526,5820732851)
        print(i,cost,g,p)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    compute()
