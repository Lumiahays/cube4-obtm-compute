"""Continuation counts using failure links. Use only after verifying the rules."""
from array import array
def count(words,depth):
    # For a factorial language, at a nonempty prefix p, continuations are
    # those of fail(p) except where a trie edge overrides the fallback.
    ids={'':0}
    for w in sorted(words):
        for i in range(len(w)-1,0,-1):
            p=w[:i]
            if p in ids: break
            ids[p]=0
    for i,p in enumerate(sorted(ids,key=lambda p:(len(p),p))):
        ids[p]=i
    n=len(ids)
    print('automaton states',n,flush=True)
    fail=array('i',[0])*n
    # A positive term enters the longer prefix, a negative term replaces a fallback.
    plus=[[] for _ in range(n)]
    minus=[[] for _ in range(n)]
    for p,i in ids.items():
        if i==0: continue
        assert p not in words
        q=p[1:]
        while q not in ids:
            assert q not in words
            q=q[1:]
        fail[i]=ids[q]
        parent=ids[p[:-1]]
        plus[parent].append(i)
        if parent:
            minus[parent].append(fail[i])
    for w in sorted(words):
        q=w[1:]
        while q not in ids:
            assert q not in words
            q=q[1:]
        minus[ids[w[:-1]]].append(ids[q])
    assert len(plus[0])==27 and not minus[0]
    del ids
    totals=[1]
    old=[1]*n
    for _ in range(depth):
        new=[0]*n
        for i in range(n):
            a=new[fail[i]]
            for j in plus[i]: a+=old[j]
            for j in minus[i]: a-=old[j]
            new[i]=a
        totals.append(new[0])
        old=new
    return totals
