"""Check solved returns by independent meet-in-the-middle on mask triples."""
from collections import Counter
from itertools import product
from masks import moves,base
from forest import lines

def small_returns():
    # Build two halves of up to three letters. The first half is left
    # unrestricted at its far end, the second must end away from z.
    halves=[Counter()]
    for d in range(1,4):
        c=Counter()
        for w in product(range(27),repeat=d):
            if any(a//9==b//9 and a//3>=b//3 for a,b in zip(w,w[1:])):continue
            s=base
            for a in w:s=frozenset(map(moves[a],s))
            c[s,w[0]//3,w[-1]//3]+=1
        halves.append(c)
    returns=[1]
    for d in range(1,7):
        i=d//2
        rhs=Counter()
        for w in product(range(27),repeat=d-i):
            if w[-1]//9==2:continue
            if any(a//9==b//9 and a//3>=b//3 for a,b in zip(w,w[1:])):continue
            s=base
            for a in reversed(w):
                s=frozenset(map(moves[a//3*3+2-a%3],s))
            rhs[s,w[0]//3]+=1
        if i==0:
            returns.append(sum(rhs[base,b] for b in range(9)))
        else:
            returns.append(sum(m*rhs[s,b] for (s,_,a),m in halves[i].items()
                               for b in range(9) if a//3!=b//3 or a<b))
    return returns

def check():
    results=small_returns()
    stored=[int(s.split()[2]) for s in lines('returns.txt') if s.startswith('return ')]
    assert results==stored
    print('Meet-in-the-middle solved returns',*results)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    check()
