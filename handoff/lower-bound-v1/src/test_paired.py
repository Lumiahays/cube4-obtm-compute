"""Independently check signed nodes, spatial witnesses and compressed paths."""
from collections import Counter,defaultdict
from itertools import permutations,product
from functools import lru_cache
from forest import Forest,lines
from paired import short_trees
from test_forest import drop_first,drop_last,normal,axis
from adaptive import read_graph

# Direct coordinate model, without the byte permutations or canonical keys.
sites=[p for p in product((-3,-1,1,3),repeat=3) if sum(abs(x)==3 for x in p)==1]
group={}
for perm in permutations(range(3)):
    for signs in product((-1,1),repeat=3):
        image=tuple(sites.index(tuple(s*p[j] for j,s in zip(perm,signs))) for p in sites)
        group[image]=tuple(perm.index(j) for j in range(3))
assert len(group)==48

def turn(c,p):
    a,t=divmod(ord(c)-97,9)
    if p[a]<3-2*(t//3):return p
    x,y,z=p
    for _ in range(1+t%3):
        x,y,z=((x,z,-y),(-z,y,x),(y,-x,z))[a]
    return x,y,z

@lru_cache(None)
def permute(w):
    images=[]
    for p in sites:
        for c in w:p=turn(c,p)
        images.append(sites.index(p))
    return images

def equivalent(a,b):
    # Given the input frame L, the output frame R is forced by a=R b L.
    x,y=permute(a),permute(b)
    for left,axes in group.items():
        if axes[axis(a[0])]!=axis(b[0]):continue
        right=[None]*24
        for i,j in enumerate(left):right[y[j]]=x[i]
        mapping=group.get(tuple(right))
        if mapping and mapping[axis(b[-1])]==axis(a[-1]):return True
    return False

def check():
    tree=Forest()
    _,_,neg=short_trees(tree)
    forbidden={s.split()[0] for s in lines('six.txt')}
    @lru_cache(None)
    def bad(w):
        assert len(w)<=6
        return any(w[i:j] in forbidden for j in range(3,len(w)+1) for i in range(j-2))
    @lru_cache(None)
    def live(w):
        return bad(w) and not bad(drop_last(w))
    deaths=set(neg)
    assert len(neg)==len(deaths)
    assert Counter(map(len,neg))==Counter({i:tree.dead[i] for i in range(5,8)})
    for w in neg:
        assert normal(w) and live(drop_first(w)) and bad(drop_last(w))
    print('Verified all',len(neg),'failed extensions by direct substring checks')
    pairs=defaultdict(list)
    for row in lines('paired.txt'):
        if row.startswith('pair '):
            _,r,a,b=row.split()
            pairs[int(r)].append((a,b))
    nodes,groups=read_graph()
    # Read the DAG backwards as a dictionary of unordered child multisets.
    ids={(i,tuple(sorted(kids))):v for v,(i,kids) in enumerate(nodes,8)}
    assert len(ids)==len(nodes)
    for r in range(3,7):
        positive=set()
        negative=set()
        for a,b in pairs[r]:
            assert len(a)==len(b)>r and a not in positive and b not in negative
            assert normal(a) and live(a)
            assert not bad(drop_first(a)) or len(drop_first(a))<r
            assert b in deaths and len(drop_first(b))>=r and equivalent(a,b)
            positive.add(a)
            negative.add(b)
        for mode,(drop,roots) in enumerate(groups[r]):
            skip=positive if mode else set()
            cancelled=negative if mode else set()
            # Bottom-up reconstruction. Pass each active subtree to its
            # unique shorter suffix, stopping at a positive term.
            layer=[defaultdict(list) for _ in range(8)]
            direct=Counter(map(len,cancelled))
            expected=Counter()
            for w in neg:
                if len(w)<=r or w in cancelled:continue
                v=drop_first(w)
                if len(v)<r:direct[len(w)]+=1
                else:layer[len(v)][v].append(len(w))
            for i in range(6,r-1,-1):
                for w,kids in layer[i].items():
                    if w in skip:continue
                    assert live(w)
                    v=drop_first(w)
                    # Descendants of a paired positive may be omitted by
                    # the generator even before the positive is reached.
                    t=w
                    while len(t)>=r and live(t) and t not in skip:t=drop_first(t)
                    if t in skip:continue
                    code=ids[i,tuple(sorted(Counter(kids).items()))]
                    if len(v)>=r and live(v):layer[len(v)][v].append(code)
                    else:expected[code]+=1
            assert expected==dict(roots) and tuple(direct[i] for i in (5,6,7))==drop
        print('threshold',r,'spatial pairs',len(positive),'both schedules verified')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    check()
