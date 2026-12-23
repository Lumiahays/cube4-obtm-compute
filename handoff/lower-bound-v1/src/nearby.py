"""A restricted forward walk on unlabelled partitions up to distance four."""
from collections import Counter
from itertools import permutations,product
from functools import lru_cache
from centres import mapping
from masks import moves,base
from returns import coefficients,lines
from forest import A

root=tuple(sorted(base))
def act(f,x):
    return tuple(sorted(map(f,x)))

def symmetry(p,s):
    return mapping(lambda *x:tuple(a*x[i] for i,a in zip(p,s)))
stabilizer=[symmetry(p,s) for p in permutations(range(3)) if p[2]==2
            for s in product((1,-1),repeat=3)]
align=[symmetry(p,(1,1,1)) for p in [(2,1,0),(0,2,1),(0,1,2)]]

def ball():
    states={root}
    for _ in range(4):
        states=states|{act(f,x) for x in states for f in moves}
    return states

def orbits(states):
    owner={}
    groups=[]
    for x in sorted(states):
        if x in owner:continue
        group=sorted({act(g,x) for g in stabilizer})
        for y in group:
            assert y in states and y not in owner
            owner[y]=len(groups)
        groups.append(group)
    assert len(owner)==len(states)
    for f in align:assert all(act(f,x) in states for x in states)
    return owner,groups

def syllables(axis):
    for powers in product(range(4),repeat=3):
        t=sum(x!=0 for x in powers)
        if t:
            yield t,[moves[9*axis+3*i+v-1] for i,v in enumerate(powers) if v]

def walk(owner,groups):
    # G_t(X,z) is the exact-length forward count excluding final z,
    # for each labelling. Pull back each possible final x or y block.
    steps=[list(syllables(a)) for a in range(2)]
    links=[]
    for group in groups:
        row=Counter()
        for a in (0,1):
            for t,turns in steps[a]:
                y=group[0]
                # Inverse blocks run through the same complete set.
                for f in turns:y=act(f,y)
                if y in owner:row[t,owner[act(align[a],y)]]+=1
        links.append([(t,i,m) for (t,i),m in row.items()])
    v=[[int(g[0]==root) for g in groups]]
    for d in range(1,24):
        v.append([sum(m*v[d-t][i] for t,i,m in row if t<=d) for row in links])
        total=sum(len(g)*n for g,n in zip(groups,v[d]))
        assert total<=2*A[d]//3
        if d<=4:assert total==2*A[d]//3
    return v

@lru_cache(None)
def model():
    owner,groups=orbits(ball())
    v=walk(owner,groups)
    rets=[int(s.split()[2]) for s in lines('returns.txt') if s.startswith('return ')]
    assert [r[owner[root]] for r in v[:7]]==rets
    return groups,v,rets

def residual(k,i,c,v):
    a=v[k-i].copy()
    for j,m in c.items():
        if i<=j:
            for h,x in enumerate(v[j-i]):a[h]-=m*x
    assert min(a)>=0
    return a

def select():
    groups,v,rets=model()
    # Keep the same inputs at both radii and for every long cut.
    limits={3:10000,4:10000,5:10000,6:10000,7:3100,8:430}
    for i,limit in limits.items():
        strength=[0]*len(groups)
        for k in (10,12,16,20,26):
            c=coefficients(rets,k,9)
            a=residual(k,i,c,v)
            for h,x in enumerate(a):
                strength[h]+=x*10**24//A[k-i]
        used=0
        for h in sorted(range(len(groups)),key=lambda h:(-strength[h],h)):
            g=groups[h]
            if not strength[h] or g[0]==root or used+len(g)>limit:continue
            used+=len(g)
            yield i,h,g

def export():
    for i,h,g in select():
        print(i,h,len(g),*(x for y in g for x in y))

def export_counts():
    from direction import weights,params
    print(*weights())
    for n in range(1,26):print(*params(n))
    groups,v,rets=model()
    profiles={}
    for i,h,g in select():
        if i not in profiles:
            profiles[i]=[residual(k,i,coefficients(rets,k,9),v) for k in range(10,27)]
        print(i,h,*(row[h] for row in profiles[i]))

if __name__=='__main__':export()
