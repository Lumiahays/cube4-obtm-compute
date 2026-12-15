from collections import Counter
from itertools import permutations, combinations
from math import comb

codes = (0,18,28,46,54,56)
norm = lambda mask: min(mask,mask^255)
mk = lambda xs: sum(1<<x for x in xs)
splits = sorted(mk(xs) for xs in combinations(range(7),4))
assert len(splits)==35
raw = tuple(splits[c//2] for c in codes)
assert raw == (0x0f,0x33,0x3c,0x5a,0x66,0x69)
span={0}
for x in raw: span|={norm(v^x) for v in span}
assert len(span)==8 and all(x==0 or x.bit_count()==4 for x in span)
omit, = span-set(raw)-{0}
assert omit==0x55
bases = {
    frozenset(norm(mk(p[j] for j in range(8) if x>>j&1)) for x in span-{0})
    for p in permutations(range(8))
}
assert len(bases)==30
charts={frozenset(B-{omitted}) for B in bases for omitted in B}
assert len(charts)==210
single=Counter(i for C in charts for i in C)
pair=Counter((i,j) for C in charts for i,j in combinations(sorted(C),2))
assert len(single)==35 and set(single.values())=={36}
assert len(pair)==315 and set(pair.values())=={10}
assert all(((i^j).bit_count()==4)==((i,j) in pair) for i,j in combinations(splits,2))
# Every 3D plane with seven nonzero weight-four splits occurs in bases:
all_planes=set()
for a,b,c in combinations(splits,3):
    v=frozenset(norm(x) for x in [a,b,c,a^b,a^c,b^c,a^b^c])
    if len(v)==7 and v<=set(splits):all_planes.add(v)
assert all_planes==bases
print('terminal masks',*(f'{x:02x}' for x in raw),'omitted',f'{omit:02x}')
print('nonzero split count',len(splits),'totally singular planes',len(bases),'six-split charts',len(charts))
print('charts per split',36,'pair-compatible splits',len(pair),'charts per compatible pair',10)
