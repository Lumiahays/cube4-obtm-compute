"""Lower bounds on forbidden completions from the geometry of centre pairs."""
from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from adaptive import Adaptive,M,N,ORBIT,scale,lines
from forest import A
from pair_moments import moments
from verify import ROOT
import lzma
from hashlib import sha256

# Offsets measured in ten-thousandths of the mean nonempty suffix
# count for n = 9,10,... . All nonnegative integer rates are valid.
WEIGHT={
    34: (16,33,52,67,81,91,98,101,103,106,104,102,99,97,93,88,75,55),
    35: (16,35,53,70,84,95,101,106,106,107,107,104,102,97,93,89,85,73,56)
}

def unit(n):
    return 16**max(0,n-10)

def errors(scale):
    e=q=r=0
    out=[0]
    for d in range(1,36):
        g=2*e+int(scale(d-1)>1)
        delta=scale(d)-scale(d-1)
        e,q,r=q+9*g+delta,r+27*g+delta,27*g+delta
        out.append(e)
    return out

def spatial_bytes():
    parts=('01-07','08-09','10-11','12-14','15-19','20-27')
    raw=b''.join(lzma.decompress((ROOT/f'data/spatial-{part}.txt.xz').read_bytes())
                 for part in parts)
    assert sha256(raw).hexdigest()=='1cb59a32e5b59d5c4b08d0be7cef07f4fd1a6e374cd16a2a4ad5aae0fd56bb72'
    return raw

def tables():
    rows=spatial_bytes().decode('ascii').splitlines()
    assert len(rows)==27
    err,old=errors(unit),errors(scale)
    hist={}
    first=None
    for n,line in enumerate(rows,1):
        level,probe,*entries=line.split()
        assert int(level)==n
        bw=list(map(int,lines('backward.txt')[n].split()))
        assert int(probe)*unit(n)<=bw[-1]*scale(n)+3*old[n]
        assert int(probe)*unit(n)+3*err[n]>=bw[-1]*scale(n)
        by_feature=Counter()
        new=[]
        prev=-1
        bot=top=0
        for cell in entries:
            idx,count=map(int,cell.split(':'))
            j,g=divmod(idx,73)
            assert 12<=g<=72 and count>0 and idx>prev
            prev=idx
            by_feature[g]+=count
            shift=max(0,j//256-1)
            lo=(j-256*shift)<<shift
            hi=lo+(1<<shift)-1
            bot+=lo*count
            top+=hi*count
            new.append((lo,g,count))
        if first is None:first=by_feature
        assert by_feature==first and sum(by_feature.values())==M
        assert sum(g*x for g,x in by_feature.items())*23==M*72*7
        assert bot*unit(n)<=2*ORBIT*sum(A[1:n+1])//3<=top*unit(n)+2*err[n]*M
        hist[n]=new
    return hist

class Supports:
    """Outside a chord the extended line bounds a concave cap from above."""
    def __init__(self,tree,k,steps=170):
        left={M*i**3//(2*steps**3) for i in range(steps+1)}|{1,6,288}
        self.x=sorted(left|{M-i for i in left})
        self.y=[tree.cap(k,x) for x in self.x]
        self.mass=6*tree.h[k]
        assert self.y[0]==0 and self.y[-1]==self.mass
        self.dx=[v-u for u,v in zip(self.x,self.x[1:])]
        self.dy=[v-u for u,v in zip(self.y,self.y[1:])]
        assert min(self.dy)>=0
        assert all(a*d>=b*c for a,b,c,d in zip(self.dy,self.dx,self.dy[1:],self.dx[1:]))
    def upper(self,m):
        i=bisect_right(self.x,m)-1
        if self.x[i]==m:return self.y[i]
        limit=self.mass
        for j in (i-1,i+1):
            if 0<=j<len(self.dx):
                limit=min(limit,self.y[j]-((self.x[j]-m)*self.dy[j]//self.dx[j]))
        return limit

def estimate(cap,cells,rate,moment):
    costs=Counter()
    for price,g,count in cells:costs[price+rate*g]+=count
    rank=prev=total=0
    for cost,count in sorted(costs.items()):
        total+=(cost-prev)*(cap.mass-cap.upper(rank))
        prev=cost
        rank+=count
    assert rank==M
    return total-rate*moment

def compute():
    tree=Adaptive()
    bounds=moments(tree)
    hist=tables()
    assert bounds[8]==(54427785900,)*2
    old={int(t[1]):int(t[3]) for row in lines('adaptive.txt') if (t:=row.split())[0]=='radius'}
    limits={(int(t[1]),int(t[2])):int(t[4]) for row in lines('relaxation.txt')
            if (t:=row.split())[0]=='cut'}
    gains={34:0,35:0}
    crossed={34:[],35:[]}
    bw=[list(map(int,row.split())) for row in lines('backward.txt')[1:]]
    for k in range(8,27):
        cap=Supports(tree,k)
        print('moment',k,*bounds[k])
        for d in (34,35):
            n=d-k
            if n<9:continue
            rate=WEIGHT[d][n-9]*(2*ORBIT*sum(A[1:n+1])//3)//(10000*M*unit(n))
            base=tree.deduction(d,k)
            assert base>=6*tree.h[k]*bw[n-1][2]*scale(n)
            new=estimate(cap,hist[n],rate,bounds[k][1])*unit(n)
            gain=max(0,new-base)
            assert gain>0
            gains[d]+=gain
            if new>limits[d,k]:crossed[d].append(k)
            print('cut',d,k,'rate',rate,'old',base,'new',new,'gain',gain)
    err=errors(scale)
    for d in (34,35):
        raw=bw[d-1][-1]*scale(d)+3*err[d]
        deduction=old[d]+gains[d]
        ratio=Fraction((6*raw-deduction)*M,6*ORBIT*N)
        assert crossed[d]==list(range(8,15))
        assert 0<ratio<Fraction({34:'0.0760756',35:'1.62143883'}[d])
        print('radius',d,'deduction',deduction,'gain',gains[d])
        print('above old method ceiling',*crossed[d])
        print('ratio',ratio,float(ratio))
        if d==34:print('conditional tail',float(1-ratio))
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    compute()
