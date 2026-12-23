"""Standalone proof checker. Python 3.10+, standard library, no generator needed."""
from collections import Counter
from itertools import product
from math import factorial
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ALPHABET = 'abcdefghijklmnopqrstuvwxyz{'
N = factorial(8)*3**7*factorial(24)**2//24**7

def slots():
    # Every sticker (including both stickers of each wing) has its own identity.
    for p in product((-3,-1,1,3), repeat=3):
        for i in range(3):
            if abs(p[i]) == 3:
                yield p, i

def action(m, slot):
    p, i = slot
    axis, rem = divmod(m, 9)
    width, ang = divmod(rem, 3)
    if p[axis] < 3-2*width:
        return slot
    v = list(p)
    b, c = (axis+1)%3, (axis+2)%3
    for _ in range(ang+1):
        v[b], v[c] = v[c], -v[b]
        if i != axis:
            i = b+c-i
    return tuple(v), i

def check(files=("six.txt","seven.txt")):
    stickers = list(slots())
    identity = bytes(range(96))
    tables = {}
    for m, ch in enumerate(ALPHABET):
        p = bytes(stickers.index(action(m,s)) for s in stickers)
        assert sorted(p) == list(identity)
        tables[ch] = bytes.maketrans(identity,p)
    def effect(word):
        v = identity
        for ch in word:
            v = v.translate(tables[ch])
        return v
    def order(w):
        return len(w),w
    forbidden = set()
    for file in files:
        with (ROOT/"data"/file).open() as f:
            for line in f:
                w, r = line.rstrip('\n').split(' ')
                assert order(w)>order(r) and effect(w)==effect(r), (w,r)
                forbidden.add(w)
    print('verified', sorted(Counter(map(len,forbidden)).items()))
    for i, a in enumerate(ALPHABET):
        for j,b in enumerate(ALPHABET):
            if i//9 == j//9 and i//3 >= j//3:
                forbidden.add(a+b)
    return forbidden

def count(forbidden, depth):
    # States are proper prefixes. Store the longest suffix that is such a prefix.
    prefixes = {w[:i] for w in forbidden for i in range(len(w))}
    index = {w:i for i,w in enumerate(sorted(prefixes))}
    arcs = []
    for u in index:
        dest = []
        for x in ALPHABET:
            v = u+x
            while v not in index and v not in forbidden:
                v = v[1:]
            if v not in forbidden:
                dest.append(index[v])
        arcs.append(dest)
    print('automaton states',len(index))
    result = [1]
    current = [0]*len(arcs)
    current[0]=1
    for _ in range(depth):
        nxt = [0]*len(arcs)
        for n,row in zip(current,arcs):
            if n:
                for j in row:
                    nxt[j]+=n
        result.append(sum(nxt))
        current=nxt
    return result

def baseline(d):
    a=[1,27,567,11745]
    while len(a)<=d:
        a.append(18*a[-1]+54*a[-2]+54*a[-3])
    return a[:d+1]

def report(a):
    s = 0
    for i,n in enumerate(a):
        s += n
        if i<=6 or i>=33:
            print(i,n,s,'%.10f'%(s/N))
    deficit = sum((35-i)*n for i,n in enumerate(a[:35]))
    print('mean >=',35-deficit/N)
    print('distance >= 35:',N-sum(a[:35]))
    assert sum(a[:35]) < N <= sum(a[:36])

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Remove -O to enable verification')
    print('N',N)
    report(baseline(35))
    rules = check()
    import fast
    counts = fast.count(rules,35)
    report(counts)
    # Check the displayed strict inequalities using only integers.
    assert 10**7*(N-sum(counts[:35])) > 9024295*N
    shortfall = sum((35-i)*n for i,n in enumerate(counts[:35]))
    assert 10**7*(35*N-shortfall) > 348974653*N
