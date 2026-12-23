"""Exact first-order indicator moment test for the 35-ball word multiset."""
from collections import Counter
from itertools import product, combinations_with_replacement
from pathlib import Path
from spectrum import geometry, A, N
import sys

kinds='CWK'
slots=dict(C=24,W=24,K=21)
labels=dict(C=6,W=24,K=7)
def layout(a,b):
    def start(t,x):
        if t=='K':return x//3 if x%3==0 else -1
        if t=='C':return geometry_c[x][0]
        return x
    pts=[(i,j) for i,j in product(range(slots[a]),range(slots[b]))
         if a!=b or (i//3!=j//3 if a=='K' else i!=j)]
    typ=[(start(a,i),start(b,j)) for i,j in pts]
    mult=Counter(t for t in typ if -1 not in t)
    return pts,typ,mult
geometry_c=geometry('C')[1]
modes=list(combinations_with_replacement(kinds,2))

def prepare():
    move={t:geometry(t)[2] for t in kinds}
    for a,b in modes:
        pts,typ,mult=layout(a,b)
        row={p:i for i,p in enumerate(pts)}
        col={p:i for i,p in enumerate(sorted(mult))}
        print(a+b,len(row),len(col))
        print(*(col.get(t,-1) for t in typ))
        for r,s in zip(move[a],move[b]):
            q=[row[r[i],s[j]] for i,j in pts]
            assert sorted(q)==list(range(len(pts)))
            print(*q)

if __name__=='__main__' and sys.argv[1]=='prepare':prepare()

sizes={3:3,4:208,5:8474,6:128207,7:773791,8:3895688}
mass=sum(A)
loss=sum(c*sum(A[i]*sum(A[:36-k-i]) for i in range(36-k)) for k,c in sizes.items())
assert max(mass,loss)<2**192

class Kernel:
    def __init__(self,a,b):
        pts,typ,mult=layout(a,b)
        self.row={p:i for i,p in enumerate(pts)}
        self.col={p:i for i,p in enumerate(sorted(mult))}
        self.mult=mult
        m,n=len(pts),len(mult)
        buf=Path('build/walk-'+a+b+'.bin').read_bytes()
        assert len(buf)==48*m*n and sys.byteorder=='little'
        self.data=[int.from_bytes(buf[i:i+24],'little') for i in range(0,len(buf),24)]
        for t,z in enumerate((mass,loss)):
            block=self.data[t*m*n:(t+1)*m*n]
            for h,j in self.col.items():assert sum(block[j::n])==mult[h]*z
            if b!='K':
                for i in range(m):assert sum(block[i*n:(i+1)*n])==z
    def pair(self,i,h,j,g):
        if (i,j) not in self.row or (h,g) not in self.col:return (0,0,0)
        m,n=len(self.row),len(self.col)
        assert N%m==0
        z=self.row[i,j]*n+self.col[h,g]
        return self.data[z],self.data[z+m*n],N*self.mult[h,g]//m

def gram():
    tables={(a,b):Kernel(a,b) for a,b in modes}
    one={}
    for t in kinds:
        q=tables[t,t]
        for i,h in product(range(slots[t]),range(labels[t])):
            g=(h+1)%labels[t]
            div=4 if t=='C' else 1
            v=[q.pair(i,h,j,g) for j in range(slots[t])]
            s=list(map(sum,zip(*v)))
            assert all(x%div==0 for x in s)
            one[t,i,h]=tuple(x//div for x in s)
            assert one[t,i,h][2]*({'K':21,'C':6,'W':24}[t])==N
    for (a,b),q in tables.items():
        for h,g in q.col:
            div=4-(a==b and h==g) if b=='C' else 1
            for i in range(slots[a]):
                v=[q.pair(i,h,j,g) for j in range(slots[b])]
                assert tuple(map(sum,zip(*v)))==tuple(x*div for x in one[a,i,h])
            div=4-(a==b and h==g) if a=='C' else 1
            for j in range(slots[b]):
                v=[q.pair(i,h,j,g) for i in range(slots[a])]
                assert tuple(map(sum,zip(*v)))==tuple(x*div for x in one[b,j,g])
    basis=[None]+[(t,i,h) for t in kinds for i in range(slots[t]-1)
                  for h in range(labels[t]-(t!='K'))
                  if not (t=='K' and h==6 and i<18 and i%3==0)]
    assert len(basis)==779
    yield len(basis)
    for r,x in enumerate(basis):
        for y in basis[r:]:
            if x is None and y is None:yield (mass,loss,N)
            elif x is None or x==y:yield one[y]
            else:
                a,i,h=x;b,j,g=y
                yield tables[a,b].pair(i,h,j,g)

unit=10**15
def matrix(num,den,marked=True):
    g=gram()
    n=next(g)
    print(n)
    for i in range(n):
        row=[]
        for j in range(i,n):
            x,y,z=next(g)
            val=((x-int(marked)*y)*den-num*z)*unit//(N*den)
            row.append(val-(n if i==j else 0))
        print(*row)

if __name__=='__main__' and sys.argv[1]=='matrix':
    matrix(int(sys.argv[2]),int(sys.argv[3]),len(sys.argv)==4)

def atoms():
    print('total',mass,'charged',loss,'states',N)
    for a,b in modes:
        q=Kernel(a,b)
        best=None
        for (i,j),(h,g) in product(q.row,q.col):
            x,y,z=q.pair(i,h,j,g)
            if best is None or (x-y)*best[1]<best[0]*z:
                best=x-y,z,i,h,j,g
        print(a+b,*best,'floor_1e9',best[0]*10**9//best[1])
if __name__=='__main__' and sys.argv[1]=='atoms':atoms()
