"""Independent tests using explicit short words and rank differences."""
from collections import Counter
from itertools import product
from forest import Forest,M
from verify import ALPHABET,ROOT

def axis(c):
    return (ord(c)-97)//9

def width(c):
    return (ord(c)-97)//3

def normal(w):
    return all(axis(a)!=axis(b) or width(a)<width(b) for a,b in zip(w,w[1:]))

def drop_first(w):
    for j in range(1,len(w)):
        if axis(w[j])!=axis(w[0]):return w[j:]
    return ''

def drop_last(w):
    return drop_first(w[::-1])[::-1]

def explicit(tree):
    # Place each known forbidden occurrence anywhere, then remove duplicates.
    rules=[s.split()[0] for s in (ROOT/'data/six.txt').read_text().splitlines()
           if s.index(' ')<=5]
    short=[{''.join(u) for u in product(ALPHABET,repeat=n) if normal(''.join(u))}
           for n in range(3)]
    bad=set()
    for w in rules:
        for i in range(6-len(w)):
            for j in range(6-len(w)-i):
                for a in short[i]:
                    for b in short[j]:
                        if normal(a+w+b):bad.add(a+w+b)
    live={w for w in bad if drop_last(w) not in bad}
    roots={w for w in live if drop_first(w) not in bad}
    edges={a+w for w in live for n in range(1,6-len(w)) for a in short[n]
           if axis(a[0])!=axis(w[0]) and axis(a[-1])==axis(a[0])
           and all(axis(c)==axis(a[0]) for c in a)}
    dead=edges-live
    assert live==roots|(edges-dead)
    for words,counts in [(live,tree.h),(roots,tree.c),(dead,tree.dead)]:
        assert Counter(map(len,words))==Counter({i:counts[i] for i in (3,4,5)})
    for k in (3,4,5):
        for r in range(3,k+1):
            starts={w for w in roots if len(w)>r}|{w for w in live if len(w)==r}
            starts|={w for w in edges if len(drop_first(w))<r<len(w)}
            assert Counter(len(w) for w in starts if len(w)<=k)==dict(tree.boundary(k,r))
            coeff=Counter()
            for words,sign in [(starts,1),(dead,-1)]:
                for w in words:
                    if len(w)>k or (sign<0 and len(w)<=r):continue
                    for a in short[k-len(w)]:
                        if not a or axis(a[-1])!=axis(w[0]):coeff[a+w]+=sign
            assert all(v in (0,1) for v in coeff.values())
            assert +coeff==Counter(w for w in live if len(w)==k)
    print('All short word identities hold. Invalid extensions at length five:',len(dead))

def ranks(tree):
    # Expand the boundary by one degree at a time. Each step removes
    # the old term, adds all children, then debits the newly exposed failures.
    p=[0,18,54,54]
    for k in range(3,36):
        for m in (0,6,288,123456,M//3,M-288,M):
            top=[tree.fw[k-i].top(m) if i>=3 else 0 for i in range(k+1)]
            low=[tree.fw[k-i].total-tree.fw[k-i].top(M-m) if i>=3 else 0 for i in range(k+1)]
            value=sum(tree.c[i]*top[i]-tree.dead[i]*low[i] for i in range(3,k+1))
            best=value
            for i in range(3,k):
                value+=tree.h[i]*(sum(p[j]*top[i+j] for j in range(1,min(3,k-i)+1))-top[i])
                value-=tree.dead[i+1]*(top[i+1]-low[i+1])
                best=min(best,value)
            assert value==tree.h[k]*top[k]
            assert best==tree.cap(k,m)
    print('Incremental and direct boundary sums agree at all 33 lengths.')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    tree=Forest()
    explicit(tree)
    ranks(tree)
