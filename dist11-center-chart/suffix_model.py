"""Proof for a single center projection. No search over full cube states."""
if not __debug__:raise RuntimeError('Assertions required')
# TPR-4x4x4-Solver e432528210ddcc4fb75586a14163b172795caa9f
# Literal Center1.move cycles from the pinned TPR source, grouped by move family.
CENTER_CYCLES = (
    ((0, 1, 2, 3),),
    ((16, 17, 18, 19),),
    ((8, 9, 10, 11),),
    ((4, 5, 6, 7),),
    ((20, 21, 22, 23),),
    ((12, 13, 14, 15),),
    ((0, 1, 2, 3), (8, 20, 12, 16), (9, 21, 13, 17)),
    ((16, 17, 18, 19), (1, 15, 5, 9), (2, 12, 6, 10)),
    ((8, 9, 10, 11), (2, 19, 4, 21), (3, 16, 5, 22)),
    ((4, 5, 6, 7), (10, 18, 14, 22), (11, 19, 15, 23)),
    ((20, 21, 22, 23), (0, 8, 4, 14), (3, 11, 7, 13)),
    ((12, 13, 14, 15), (1, 20, 7, 18), (0, 23, 6, 17)),
)

# Literal EdgeCube.move cycles.  Their permutation parity derives the enhanced bit.
EDGE_CYCLES = (
    ((0, 1, 2, 3), (12, 13, 14, 15)),
    ((11, 15, 10, 19), (23, 3, 22, 7)),
    ((0, 11, 6, 8), (12, 23, 18, 20)),
    ((4, 5, 6, 7), (16, 17, 18, 19)),
    ((1, 20, 5, 21), (13, 8, 17, 9)),
    ((2, 9, 4, 10), (14, 21, 16, 22)),
    ((0, 1, 2, 3), (12, 13, 14, 15), (9, 22, 11, 20)),
    ((11, 15, 10, 19), (23, 3, 22, 7), (2, 16, 6, 12)),
    ((0, 11, 6, 8), (12, 23, 18, 20), (3, 19, 5, 13)),
    ((4, 5, 6, 7), (16, 17, 18, 19), (8, 23, 10, 21)),
    ((1, 20, 5, 21), (13, 8, 17, 9), (14, 0, 18, 4)),
    ((2, 9, 4, 10), (14, 21, 16, 22), (7, 15, 1, 17)),
)

I=tuple(range(24))
F=0xffffff
A=0xff0000
J=0xfff
MOVES=(*range(18),19,21,22,23,25)
CODES=(0,18,28,46,54,56)
SPLITS=[v<<16 for v in range(128) if v.bit_count()==4]
GOALS={(255,SPLITS[c//2],0):c for c in CODES}
def perm(cycles,m):
    p=list(I)
    for q in cycles[m//3]:
        for i,s in enumerate(q): p[s]=q[(i+m%3+1)%4]
    return tuple(p)
def sign(p):
    return sum(p[i]>p[j] for i in I for j in range(i+1,24))%2
def inverse(m):
    return m+2-2*(m%3)
def act(p,x):
    return sum(1<<p[i] for i in I if x>>i&1)
def tables(p):
    def table(i):
        ar=[0]
        for j in p[i:i+8]: ar += [v|(1<<j) for v in ar]
        return ar
    return tuple(table(i) for i in [0,8,16])
def fast(ts,x):
    return ts[0][x&255]|ts[1][(x>>8)&255]|ts[2][x>>16]
def half(x,base=F):
    return min(x,base^x)
CP=[perm(CENTER_CYCLES,m) for m in range(36)]
EP=[perm(EDGE_CYCLES,m) for m in range(36)]
PM=list(map(sign,EP))
TC=list(map(tables,CP)); TE=list(map(tables,EP))
assert all(act(CP[m],A)==A for m in MOVES)
for m in range(36):
    for ps in (CP,EP):
        assert tuple(ps[inverse(m)][i] for i in ps[m])==I
    assert PM[m]==(m>=18 and m%3!=1)
def step(s,m):
    b,c,p=s
    return half(fast(TC[m],b),65535),half(fast(TC[m],c),A),p^PM[m]
def backward(w):
    return tuple(map(inverse,reversed(w)))
