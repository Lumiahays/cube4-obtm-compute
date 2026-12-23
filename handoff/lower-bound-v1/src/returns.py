"""Tighten rank bounds by cutting a returning initial word from signed terms."""
from bisect import bisect_right
from fractions import Fraction as Q
import lzma
from hashlib import sha256
from relaxation import top_lower
from directional import coefficient_table,extrema,vectors,dot,A
from directional import (Adaptive,Supports,lines,M,N,ORBIT,ROOT,scale,errors,unit,
                         weights,bounds,tables,params,weighted_bytes)

def coefficients(rets,k,l):
    # First-return blocks of at most six letters. Stop at the first block
    # boundary at or beyond k-l, retaining at least three letters.
    assert 3<=l<k and l<=9
    first=[0]
    for i,r in enumerate(rets[1:],1):
        first.append(r-sum(first[u]*rets[i-u] for u in range(1,i)))
    assert min(first)>=0
    paths=[1]+[0]*(k-3)
    for r in range(k-l):
        for a,n in enumerate(first[1:],1):
            if r+a<=k-3:paths[r+a]+=paths[r]*n
    return {j:paths[k-j] for j in range(3,l+1) if paths[k-j]}

class Residual:
    # U_i(m) bounds the residual mass in any m inputs per signed factor.
    def __init__(self,tree,k,c):
        self.parts=[]
        self.h=[0]*(k+1)
        self.h[k]=tree.h[k]-sum(v*tree.h[j] for j,v in c.items())
        for i in range(3,k+1):
            f=tree.fw[k-i]
            pieces=[]
            removed=width=0
            for j,v in c.items():
                if j<i:continue
                g=tree.fw[j-i]
                removed+=v*g.total
                size=sum(m for _,hi,m in g.bins if hi>0)
                pieces.append((g,v,size))
                width+=size
            total=f.total-removed
            assert 0<=total and width<=M and removed<=f.top(width)
            shifts={0:0,width:removed}
            for q in (6,60,600,6000,60000,600000):
                if q>=width:break
                u=z=0
                for g,v,size in pieces:
                    m=min(size,q)
                    u+=m
                    z+=int(v*top_lower(g,m))
                shifts[u]=max(shifts.get(u,0),z)
            self.parts.append((f,tree.c[i],tree.dead[i],shifts,total))
        assert sum((a-b)*v for f,a,b,shifts,v in self.parts)==6*self.h[k]
    def cap(self,k,m):
        value=0
        for f,a,b,shifts,v in self.parts:
            def upper(x):
                return min(f.top(min(x+u,M))-z for u,z in shifts.items())
            if a:value+=a*upper(m)
            if b:value-=b*(v-upper(M-m))
        return value

class Signed:
    """A signed rank upper bound is concave but can decrease near M."""
    def __init__(self,tree,k,c,steps=100,row=None):
        if row is None:row=Residual(tree,k,c)
        left={M*i**3//(2*steps**3) for i in range(steps+1)}|{1,6,288}
        self.x=sorted(left|{M-i for i in left})
        self.y=[row.cap(k,x) for x in self.x]
        self.mass=6*row.h[k]
        assert self.y[0]==0 and self.y[-1]==self.mass
        self.dx=[v-u for u,v in zip(self.x,self.x[1:])]
        self.dy=[v-u for u,v in zip(self.y,self.y[1:])]
        assert all(a*d>=b*c for a,b,c,d in zip(self.dy,self.dx,self.dy[1:],self.dx[1:]))
    def upper(self,m):
        i=bisect_right(self.x,m)-1
        if m==self.x[i]:return self.y[i]
        return min(self.y[j]-((self.x[j]-m)*self.dy[j]//self.dx[j])
                   for j in (i-1,i+1) if 0<=j<len(self.dx))

def costs_raw():
    raw=lzma.decompress((ROOT/'data/return-cost.txt.xz').read_bytes())
    assert sha256(raw).hexdigest()=='35b04959a4b7a99b706382555914e5eccf31fc623966f29e77b071f4c3d9a861'
    return raw

def read(tree,ranges):
    rets=[]
    witnesses={}
    factor={}
    for s in lines('returns.txt'):
        a,i,*rest=s.split()
        i=int(i)
        if a=='return':
            q,m=map(int,rest)
            assert len(rets)==i
            assert 6*m==sum(v for _,hi,v in tree.fw[i].bins if hi>0)
            rets.append(q)
        elif a=='factor':
            factor[i]=int(rest[0])
        else:
            assert a=='end'
            size,num,z=map(int,rest)
            assert num==tree.h[i] and ranges[i][0]<=z<=ranges[i][1]
            if i<=7:assert 0<size<=int(lines('coupled.txt')[i-3].split()[3])
            witnesses[i]=z
    assert factor=={**{i:tree.c[i] for i in range(3,10)},**{-i:tree.dead[i] for i in range(5,10)}}
    assert len(rets)==7 and sorted(witnesses)==list(range(3,10))
    return rets,witnesses

def refine(tree,w,ranges,g9):
    # Subtract all known signed rows from the observed moment at k=9.
    exact=coefficient_table('directional-pairs.txt','boundary-pairs.txt')
    num,row=coefficient_table('directional-padded.txt','padded.txt')[9]
    f=list(vectors())
    true9=g9-sum((1 if i>0 else -1)*dot(f[9-abs(i)],a) for i,(_,a) in exact.items())
    assert true9%6==0
    yes=true9//6
    no=dot(row,f[0])//6-yes
    c=tree.c[9]
    print('axial',c,yes,num-c,no)
    out={}
    for k in range(9,27):
        t=k-9
        b=4*A[t] if t else 6
        p=dot(f[t],row)
        lo,hi=extrema(f[t],b,w)
        old=min(c*hi,p-(num-c)*lo)
        new=min(extrema(f[t],b,w,c,yes)[1],p-extrema(f[t],b,w,num-c,no)[0])
        # The old upper bound is the sum before any global truncation.
        low,upper=ranges[k]
        assert upper<1176*6*tree.h[k] and new<=old
        out[k]=upper-old+new
        assert low<=out[k]<=upper
    assert out[9]==g9
    return out

def cost_tables(tree,witnesses):
    probes=weighted_bytes().decode().splitlines()
    rows=costs_raw().decode().splitlines()
    assert len(rows)==19*8
    hist={}
    dots={}
    for n in range(9,28):
        i=8*(n-9)
        assert rows[i].split()==['depth',str(n),probes[n-8].split()[1]]
        mu,w=params(n)
        for j in range(3,10):
            label,k,dot,empty,*row=rows[i+j-2].split()
            assert label=='cost' and int(k)==j
            values=[tuple(map(int,s.split(':'))) for s in row]
            assert all(a[0]<b[0] for a,b in zip(values,values[1:]))
            assert all(0<=p<32768 and p%16==0 and m>0 for p,m in values)
            assert sum(m for _,m in values)==tree.h[j]
            assert 0<=int(empty)<=tree.h[j]
            bot=6*sum(p*m for p,m in values)
            exact=6*int(dot)*8192*130000+8192*w*witnesses[j]*mu
            assert bot*mu*130000<=exact
            if values[-1][0]<32752:
                assert exact<(bot+17*6*tree.h[j])*mu*130000
            hist[n,j]=values
            dots[n,j]=6*(int(dot)*unit(n)+int(empty))
    return hist,dots

def common(tree,k,n,cap,choices,short,full,high,tight):
    # At each price threshold, use whichever cut proves the greatest
    # remaining mass. A coarse price rounded down underestimates this tail.
    tails={}
    for j in range(3,10):
        row=[0]*2049
        for price,m in short[n,j]:row[price//16]=6*m
        for p in range(2047,-1,-1):row[p]+=row[p+1]
        assert row[0]==6*tree.h[j]
        tails[j]=row
    data=[]
    for c,grid in choices:
        left=[sum(v*tails[j][p] for j,v in c.items()) for p in range(2049)]
        assert grid.mass+left[0]==cap.mass
        data.append((grid,left))
    rank=old=value=prev=0
    for price,m in full[n]:
        start=cap.mass-cap.upper(rank)
        best=start
        for grid,left in data:
            best=max(best,grid.mass-grid.upper(rank)+left[(price+15)//16])
        assert 0<=start<=best<=cap.mass
        old+=start*(price-prev)
        value+=best*(price-prev)
        prev=price
        rank+=m
    assert rank==M
    mu,w=params(n)
    def bound(x,high):
        return -((-mu*unit(n)*(130000*x-8192*w*high))//(8192*130000))
    return bound(old,high),bound(value,high),bound(value,tight)

def compute():
    tree=Adaptive()
    w=weights()
    ranges=bounds(tree,w)
    rets,moments=read(tree,ranges)
    tight=refine(tree,sorted(w),ranges,moments[9])
    short,dots=cost_tables(tree,moments)
    full=tables(w)
    old=[row.split() for row in lines('directional.txt')]
    cuts={(int(t[1]),int(t[2])):int(t[6]) for t in old if t[0]=='cut'}
    deductions={int(t[1]):int(t[3]) for t in old if t[0]=='radius'}
    gains={34:0,35:0}
    improved={34:[],35:[]}
    limits={(int(t[1]),int(t[3])):int(t[5]) for s in lines('price-limit.txt')
            if (t:=s.split())[0]=='cut'}
    crossed=[[],[]]
    lifted={34:0,35:0}
    axial={34:0,35:0}
    for k in range(8,27):
        if k>=10:
            cap=Supports(tree,k)
            choices=[]
            for l in (9,8):
                c=coefficients(rets,k,l)
                grid=Signed(tree,k,c)
                choices.append((c,grid))
            print('cutoff',k,'known',cap.mass-choices[0][1].mass,'total',cap.mass)
        for d in (34,35):
            n=d-k
            if n<9:continue
            base=cuts[d,k]
            if k<10:
                new=dots[n,k]
            else:
                check,shared,new=common(tree,k,n,cap,choices,short,full,ranges[k][1],tight[k])
                print("shared",d,k,shared-check,"axial",new-shared)
                assert check==base and new>shared>check
                lifted[d]+=shared-check
                axial[d]+=new-shared
            if d==35:
                for method in range(2):
                    if new>limits[k,method]:crossed[method].append(k)
            gain=max(0,new-base)
            gains[d]+=gain
            if gain:improved[d].append(k)
            print('cut',d,k,'old',base,'new',new,'gain',gain)
    assert crossed==[list(range(8,18)),list(range(8,13))]
    for j,a in enumerate(crossed):print('above exact mean ceiling',j,*a)
    for d in (34,35):
        raw=int(lines('backward.txt')[d].split()[-1])*scale(d)+3*errors(scale)[d]
        deduction=deductions[d]+gains[d]
        ratio=Q((6*raw-deduction)*M,6*ORBIT*N)
        assert improved[d]==list(range(8,d-8))
        assert 0<ratio<Q({34:'0.075869984',35:'1.61740356'}[d])
        print('direct',d,gains[d]-lifted[d]-axial[d],'lift',lifted[d],'axial',axial[d])
        print('improved',d,*improved[d])
        print('radius',d,'deduction',deduction,'gain',gains[d])
        print('ratio',ratio,float(ratio))
        if d==34:print('conditional tail',float(1-ratio))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    compute()
