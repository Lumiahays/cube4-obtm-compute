"""Small independent tests of the short probes and the pricing inequality."""
from itertools import product
from nearby import act,ball,moves,model,orbits,walk
from reentry import Adaptive,probes,prices_for

def check():
    g,v,_=model()
    w=probes(Adaptive())
    b=ball()
    larger=b|{act(f,x) for f in moves for x in b}
    owner,groups=orbits(larger)
    assert (len(larger),len(groups))==(126031,8557)
    five=[[row[owner[h[0]]] for h in g] for row in walk(owner,groups)]
    assert all(x>=y for a,b in zip(five,v) for x,y in zip(a,b))
    assert w[:7]==five[:7]
    print('Checked the probes through length six using the five-step ball.')
    # Include zero weights, ties, fractional breakpoints and both signs.
    items=[(0,3,2,1),(5,7,0,2),(2,0,1,3),(3,2,4,2),(6,4,8,2),(0,0,3,1)]
    points=list(product(*(range(m,-1,-1) for a,b,x,m in items)))
    def dot(y,j):return sum(v*q[j] for v,q in zip(y,items))
    P=[dot(y,0) for y in points]
    B=[dot(y,1) for y in points]
    truth=[p+dot(y,2) for p,y in zip(P,points)]
    for s in (0,1):
        solo,both=prices_for(items,P,B,s)
        assert all((x<=y<=z if not s else x>=y>=z) for x,y,z in zip(solo,both,truth))
        assert solo!=both
    print('Checked both signs on',len(points),'integer selections.')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    check()
