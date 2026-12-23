"""Lower certificate for the labelled permutation group by stabilizer orbits."""
from math import factorial,prod
from random import Random
from verify import action, slots, N

def main():
    s=list(slots())
    identity=bytes(range(256))
    moves=[bytes.maketrans(identity[:96],bytes(s.index(action(m,x)) for x in s)) for m in range(27)]
    assert all(sorted(t)==list(identity) for t in moves)
    # One sticker per corner, one per wing, then all centres.
    base=[]
    for k in (3,2,1):
        seen=set()
        for i,(p,a) in enumerate(s):
            if sum(abs(x)==3 for x in p)==k and p not in seen:
                seen.add(p)
                base.append(i)
    assert len(base)==56
    trans=[{x:identity} for x in base]
    target=factorial(7)*3**6*factorial(24)**2//2
    rng=Random(4)
    g=identity
    for trial in range(1,10001):
        for _ in range(20):
            g=g.translate(rng.choice(moves))
        h=g
        for x,row in zip(base,trans):
            y=h[x]
            if y not in row:
                row[y]=bytes.maketrans(h,identity)
                break
            h=h.translate(row[y])
        order=prod(map(len,trans))
        if order>=target: break
    print('orbit lower bounds',list(map(len,trans)))
    print('labelled group lower bound',order)
    assert order==target and order*2==N*factorial(4)**6
    print('unlabelled states',N)
if __name__=='__main__':
    if not __debug__: raise SystemExit('Remove -O to enable checks')
    main()
