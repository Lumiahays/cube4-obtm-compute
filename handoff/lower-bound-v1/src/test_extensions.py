"""Independent checks using ordinary move letters instead of shell matrices."""
from collections import Counter
from itertools import permutations,product
from centres import P,bitset
from masks import moves
from renewal import first_bad
from verify import ROOT,ALPHABET,baseline

def target_orbit():
    cells=[set() for _ in range(3)]
    for z,s in zip((3,1,-1,-3),(27,2319,6364,50)):
        for x,y in ([(1,1)] if abs(z)==3 else [(3,1),(3,-1)]):
            for _ in range(4):
                cells[s%3].add((x,y,z))
                s//=3
                x,y=-y,x
        assert s==0
    assert list(map(len,cells))==[8,8,8]
    # Omit the six colour names, keep all spatial symmetries.
    orbit=set()
    for r in permutations(range(3)):
        for sign in product((-1,1),repeat=3):
            def index(p):
                return P.index(tuple(p[i]*s for i,s in zip(r,sign)))
            orbit.add(tuple(sorted(bitset(index(p) for p in c) for c in cells)))
    assert len(orbit)==48
    return orbit

def direct_target():
    orbit=target_orbit()
    ref=(ROOT/'data/backward.txt').read_text().splitlines()
    current=Counter((s,-1) for s in orbit)
    reached=Counter()
    for d in range(1,4):
        nxt=Counter()
        for (s,last),v in current.items():
            for a,f in enumerate(moves):
                if last>=0 and last//9==a//9 and last//3>=a//3:continue
                x=tuple(sorted(f(m) for m in s))
                nxt[x,a]+=v
                if a//9!=2:reached[x]+=v
        current=nxt
        assert sum(nxt.values())==48*baseline(d)[d]
        assert max(reached.values())==int(ref[d].split()[3])
    print('Independent three-layer reverse counts agree')

def direct_bad():
    rules={line.split()[0] for line in (ROOT/'data/six.txt').read_text().splitlines()}
    count=[0]*5
    def search(s,prev,failed):
        if len(s)==4:return
        for a,ch in enumerate(ALPHABET):
            same=prev>=0 and a//9==prev//9
            if same and prev//3>=a//3:continue
            if not same and failed:continue
            w=s+ch
            triggered=failed or w[-3:] in rules or w in rules
            if triggered:count[len(w)]+=1
            search(w,a,triggered)
    search('',-1,False)
    ref=[int(l.split()[1]) for l in (ROOT/'data/protected.txt').read_text().splitlines()[:36]]
    assert count==first_bad(ref)[:5]
    print('First bad blocks through length four agree',count)

def compare_tracks():
    old=(ROOT/'data/protected.txt').read_text().splitlines()
    for h in (0,1):
        rows=(ROOT/f'build/check-{h}.txt').read_text().splitlines()
        assert len(rows)==36
        for i,row in enumerate(rows):
            n,*bins=map(int,row.split())
            assert i==n and sum(bins)==int(old[36*h+i].split()[2])
    print('All 72 sparse and dense tracker counts agree')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    direct_target()
    direct_bad()
    compare_tracks()
