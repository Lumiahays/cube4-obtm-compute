"""Small signed suffix trees, with equivalent centre actions cancelled."""
from collections import Counter, defaultdict
from itertools import permutations, product
from centres import P
from verify import ALPHABET, ROOT, action
from test_forest import axis, normal, drop_first, drop_last
from forest import Forest

I=bytes(range(24))
def table(f):
    p=bytes(P.index(f(x)) for x in P)
    assert sorted(p)==list(I)
    return bytes.maketrans(I,p)

T={c:table(lambda p:action(i,(p,0))[0]) for i,c in enumerate(ALPHABET)}
to_z=[[] for _ in range(3)]
for perm in permutations(range(3)):
    for sign in product([1,-1],repeat=3):
        to_z[perm[2]].append(table(lambda p:tuple(s*p[i] for s,i in zip(sign,perm))))
from_z=[[bytes.maketrans(g[:24],I) for g in group] for group in to_z]
# Canonical output frame. Keep all minimizers of the first coordinate.
out=[[tuple(g for g in group if g[i]==min(h[i] for h in group))
      for i in I] for group in to_z]

def effect(w):
    t=I
    for a in w:t=t.translate(T[a])
    return t

def key(w):
    perm=bytes.maketrans(I,effect(w))
    outputs=out[axis(w[-1])]
    best=None
    for g in from_z[axis(w[0])]:
        x=g[:24].translate(perm)
        for h in outputs[x[0]]:
            y=x.translate(h)
            if best is None or y<best:best=y
    return best

def blocks():
    b=[[''],[],[],[]]
    for a in range(3):
        for v in product(range(4),repeat=3):
            w=''.join(ALPHABET[9*a+3*i+x-1] for i,x in enumerate(v) if x)
            if w:b[len(w)].append(w)
    return b

def short_trees(tree):
    rules={s.split()[0] for s in (ROOT/'data/six.txt').read_text().splitlines()}
    def good(w):
        return all(w[i:j] not in rules for j in range(3,len(w)+1) for i in range(j-2))
    parts=blocks()
    starts={c:[''] for c in ALPHABET}
    ends={c:[''] for c in ALPHABET}
    for c in ALPHABET:
        for w in parts[1]+parts[2]:
            if axis(w[0])==axis(c):
                if normal(w+c):starts[c].append(w)
                if normal(c+w):ends[c].append(w)
    roots=[set() for i in range(7)]
    for w in rules:
        for a in starts[w[0]]:
            for b in ends[w[-1]]:
                if len(a)+len(w)+len(b)>6:continue
                x=a+w+b
                if good(drop_first(x)) and good(drop_last(x)):
                    roots[len(x)].add(x)
    live=[[] for i in range(7)]
    dead=[]
    for i in range(3,7):
        assert len(roots[i])==tree.c[i]
        live[i]=sorted(roots[i])
        for j in range(1,4):
            for a in parts[j]:
                for v in live[i-j]:
                    if axis(a[0])==axis(v[0]):continue
                    u=a+v
                    if good(drop_last(u)):live[i].append(u)
                    else:dead.append(u)
        assert len(live[i])==tree.h[i]
        assert sum(len(x)==i for x in dead)==tree.dead[i]
    # For a failing prepended syllable the shortest bad prefix ending
    # at a syllable boundary is itself a root. Index its tail. In particular
    # all losses at length 7 follow from information through length 6.
    index=defaultdict(list)
    for group in roots:
        for w in group:
            v=drop_first(w)
            index[v,len(w)-len(v)].append(w[:len(w)-len(v)])
    for n in (4,5,6):
        for w in live[n]:
            for i in range(1,n):
                if axis(w[i-1])!=axis(w[i]):
                    for a in index.get((w[:i],7-n),()):
                        dead.append(a+w)
    assert len(set(dead))==len(dead)==sum(tree.dead[:8])
    return roots,live,sorted(dead)

def frontier(deaths,r,roots):
    # Collect only paths leading to one of the remaining negative terms.
    parents=defaultdict(set)
    direct=Counter()
    for w in deaths:
        if len(w)<=r:continue
        u=drop_first(w)
        if len(u)<r:
            direct[len(w)]+=1
            continue
        while len(u)>=r:
            parents[u].add(w)
            if u in roots[len(u)]:break
            w,u=u,drop_first(u)
    return parents,direct

def shape_counts(deaths,r,removed,roots):
    parents,direct=frontier(deaths,r,roots)
    def shape(w):
        if w not in parents:return (len(w),())
        return (len(w),tuple(sorted(shape(x) for x in parents[w])))
    trees=Counter(shape(w) for w in parents if (w in roots[len(w)] or len(drop_first(w))<r) and w not in removed)
    return trees,direct

def prepare(tree):
    roots,live,dead=short_trees(tree)
    by_key=defaultdict(list)
    for w in dead:
        if len(w)<=6:by_key[len(w),key(w)].append(w)
    candidates=defaultdict(list)
    # For r <= 5, the non-root positive terms of length 5 or 6
    # either have length r or have jumped strictly past r.
    for i in (5,6):
        for w in live[i]:
            j=0 if w in roots[i] else len(drop_first(w))
            if j>=5:continue
            pair=(i,key(w))
            if pair in by_key:candidates[pair].append((j,w))
    for r in (3,4,5,6):
        parents,_=frontier(dead,r,roots)
        used=set()
        removed=set()
        pairs=[]
        for pair,neg in by_key.items():
            if pair[0]<=r:continue
            pos=[w for j,w in candidates[pair] if j<r]
            # Prefer roots that have no failing children. Pair isolated
            # negatives first, so dense families can still expand together.
            pos.sort(key=lambda w:(len(parents.get(w,())),w))
            options=[w for w in neg if len(drop_first(w))>=r]
            options.sort(key=lambda w:(len(parents[drop_first(w)]),w))
            for a,b in zip(pos,options):
                assert a not in removed and b not in used
                removed.add(a)
                used.add(b)
                pairs.append((a,b))
        residual=[w for w in dead if w not in used]
        trees,direct=shape_counts(residual,r,removed,roots)
        cancelled=direct+Counter(map(len,used))
        plain,jumps=shape_counts(dead,r,set(),roots)
        yield r,sorted(pairs),cancelled,trees,plain,jumps

def graph(tree):
    # Leaves at lengths 0..7 use their length as ID. Nontrivial subtrees
    # are interned in postorder. Each edge records its multiplicity.
    ids={}
    for r,pairs,counts,trees,plain,jumps in prepare(tree):
        print('boundary',r,len(pairs),len(trees),len(plain))
        for a,b in pairs:print('pair',r,a,b)
        def encode(t):
            i,kids=t
            if not kids:return i
            if t not in ids:
                refs=Counter(map(encode,kids))
                ids[t]=8+len(ids)
                print('node',ids[t],i,*[f'{v}:{refs[v]}' for v in sorted(refs)])
            return ids[t]
        for tag,items,drop in [('plain',plain,jumps),('paired',trees,counts)]:
            refs=sorted((encode(t),c) for t,c in sorted(items.items()))
            print('use',r,tag,*(drop[i] for i in (5,6,7)),*[f'{i}:{c}' for i,c in refs])

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    graph(Forest())
