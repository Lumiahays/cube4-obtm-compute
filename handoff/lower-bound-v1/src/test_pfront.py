"""Check partial releases with all three axes, and the old fixed cut by enumeration."""
from collections import Counter,defaultdict
from itertools import combinations,product
from struct import iter_unpack
from spectrum import geometry
from masks import base,moves
from verify import ROOT

root=ROOT/'build/pcontrol'
wing=geometry('W')[2]
def read(path,d):
    return iter_unpack('=QQQ',(path/f'build/pfront-{d}.bin').read_bytes())
def peak(row):
    return max((row[a,b,c]+max(row[b,c,a],row[c,a,b]) for a,b,c in list(row)),default=0)
def small():
    active=[{(-1,tuple(sorted(base)),(0,2,8)):1}]
    for d in range(1,7):
        rows=defaultdict(Counter)
        for j in range(1,min(3,d)+1):
            for (last,x,w),n in active[d-j].items():
                for a in range(3):
                    if a==last:continue
                    for widths in combinations(range(3),j):
                        for angles in product(range(3),repeat=j):
                            y,v=x,w
                            for b,r in zip(widths,angles):
                                m=a*9+3*b+r
                                y=tuple(sorted(moves[m](u) for u in y))
                                v=tuple(wing[m][u] for u in v)
                            rows[a,y][v]+=n
        live={};expect={}
        for (a,x),row in rows.items():
            t=[0,0,2,5,10**9,10**9,10**9][d]
            low=Counter({w:n for w,n in row.items() if n<=t})
            m=peak(low)
            for (i,j,k),n in row.items():
                if n<=t:continue
                u,v=row[j,k,i],row[k,i,j]
                q=min(n,m//2 if max(u,v)>t else m,
                      m-(u if u<=t else 0),m-(v if v<=t else 0))
                low[i,j,k]=q
                if n>q:live[a,x,(i,j,k)]=n-q
            assert peak(low)==m
            if a==2 and m:expect[x[0]*2**24+x[2]]=sum(low.values()),m
        active.append(live)
        got=list(read(root,d))
        assert len(got)==len(expect) and all(expect[x]==(n,m) for x,n,m in got)
    print('checked sparse releases and full masks through depth 6')
def old():
    hist=Counter()
    for d in (6,7,8):
        hist.update((d,n,m) for _,n,m in read(root/'large',d))
    assert ['%d %d %d %d'%(*k,hist[k]) for k in sorted(hist)]==(ROOT/'data/tail-prefix.txt').read_text().splitlines()
    print('checked all three exact cut histograms')
if __name__=='__main__':small();old()
