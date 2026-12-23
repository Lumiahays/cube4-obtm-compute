"""Fit a univariate square on the pilot only. Ratios here are estimates."""
from fractions import Fraction as Q
from math import sqrt,hypot
from statistics import stdev
from bridge_report import wings,N,M
from pathlib import Path
import sys
scale=Q(wings()[35]*12144*M,N*288*2**35)
center=600000
step=200000
def moments(xs,degree):
    h=[0]*(degree+1)
    for s in xs:
        y=s+center
        z=1
        for i in range(degree+1):
            h[i]+=z
            z*=y
    return h

def scan():
    rows=list(groups('train',8,200))
    controls=list(ref(150328))
    assert len(controls)==1000000
    best=(-1000,None)
    for l in range(800000,1100000,25000):
        x=[sum(max(-s-l,0) for s in r) for r in rows]
        z=[-s-l for s in controls if s<-l]
        ratio=float(scale)*sum(x)*len(controls)/(len(x)*sum(z))
        err=ratio*hypot(stdev(x)*sqrt(len(x))/sum(x),sqrt(sum(y*y for y in z))/sum(z))
        merit=(1-ratio)/err
        print('level',-l,'ratio %.8f approximate_SE %.8f merit %.8f'%(ratio,err,merit))
        best=max(best,(merit,-l))
    assert best[1]==-925000

def pilot():
    xs=[s for r in groups('train',8,200) for s in r]
    return moments(xs,12),moments(ref(150328),12)

def fit(a,b,d):
    # Positive pivots test, followed by backsubstitution fixing the top coefficient.
    def elim(z):
        t=[Q(x,192)*scale-z*Q(y,b[0]) for x,y in zip(a,b)]
        g=[t[i:i+d+1] for i in range(d+1)]
        for i in range(d+1):
            if g[i][i]<=0:return
            for j in range(i+1,d+1):
                q=g[j][i]/g[i][i]
                for k in range(i+1,d+1):g[j][k]-=q*g[i][k]
        return g
    lo,hi=0,2000000000
    while hi-lo>1:
        mid=(lo+hi)//2
        if elim(Q(mid,10**9)):lo=mid
        else:hi=mid
    g=elim(Q(lo,10**9))
    x=[Q(1)]*(d+1)
    for i in reversed(range(d)):
        x[i]=-sum(x[j]*g[i][j] for j in range(i+1,d+1))/g[i][i]
    x=[v*step**i for i,v in enumerate(x)]
    h=max(map(abs,x))
    return lo,[round(10**6*v/h) for v in x]

def square(p):
    v=[0]*(2*len(p)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(p):v[i+j]+=a*b
    return v

def dot(p,h):return sum(Q(x*y,step**i) for i,(x,y) in enumerate(zip(p,h)))
def groups(name,start,end):
    rows=Path('build/'+name+'-s.txt').read_text().splitlines()
    assert len(rows)==end-start
    for i,row in enumerate(rows,start):
        j,*v=map(int,row.split())
        assert i==j
        yield v
def ref(seed):
    with open('build/ref-'+str(seed)+'.txt') as f:yield from map(int,f)
def grid(a,b):
    assert b[0]==1000000
    for d in range(7):
        lo,p=fit(a,b,d)
        u=square(p)
        x=dot(u,a)*scale*b[0]/(dot(u,b)*192)
        assert 0<=x-Q(lo,10**9)<Q(1,10**6)
        print('pilot',d,lo,*p,'ratio',format(float(x),'.8f'))
if __name__=='__main__' and sys.argv[1]=='pilot':
    a,b=pilot()
    print('word',*a)
    print('ref',*b)
    grid(a,b)
    scan()

def weights(p):
    return [c*step**(len(p)-1-i) for i,c in enumerate(p)]
def weight(c,s):
    if c is None:return max(0,-925000-s)
    x=s+center
    z=0
    for v in reversed(c):z=z*x+v
    return z*z
def collect(name,start,end,seed,p):
    c=weights(p) if p else None
    print(name,start,end,seed)
    for i,r in enumerate(groups(name,start,end),start):
        w=[weight(c,s) for s in r]
        print('group',i,len(r),sum(w),max(w,default=0))
    n=z=t=m=0
    for s in ref(seed):
        w=weight(c,s)
        n+=1;z+=w;t+=w*w;m=max(m,w)
    assert n==1000000
    print('uniform',n,z,t,m)

def report(src):
    name,start,end,seed=next(src).split()
    start,end=int(start),int(end)
    hits=peak=0
    x=[]
    for i in range(start,end):
        tag,j,h,w,k=next(src).split()
        assert tag=='group' and int(j)==i
        hits+=int(h);x.append(int(w));peak=max(peak,int(k))
    tag,n,z,t,m=next(src).split()
    n,z,t,m=map(int,(n,z,t,m))
    assert tag=='uniform' and n==1000000 and 0<m<=z and t*n>=z*z
    a=scale*n/z
    ratio=a*Q(sum(x),len(x))
    se1=float(a)*stdev(x)/sqrt(len(x))
    se2=float(ratio)*sqrt(Q(t*n-z*z,(n-1)*z*z))
    err=hypot(se1,se2)
    print(name,'groups',len(x),'hits',hits,'ratio %.8f SE %.8f word_SE %.8f ref_SE %.8f'%(ratio,err,se1,se2))
    print('max_share word %.8f ref %.8f ref_ESS %.2f'%(peak/sum(x),m/z,z*z/t))
    return ratio,se1,se2,len(x)
if __name__=='__main__' and sys.argv[1]=='collect':
    a,b=[list(map(int,l.split()[1:])) for l in Path('build/poly-grid.txt').read_text().splitlines()[:2]]
    p=fit(a,b,6)[1]
    print('word',*a)
    print('ref',*b)
    for f in (p,None):
        if not f:collect('train',8,200,150328,f)
        collect('val',200,392,205864,f)
        collect('fresh',392,512,352104,f)
if __name__=='__main__' and sys.argv[1]=='check':
    src=iter(Path(sys.argv[2]).read_text().splitlines())
    a,b=[list(map(int,next(src).split()[1:])) for _ in range(2)]
    grid(a,b)
    for kind in ['square','hinge']:
        print(kind)
        if kind=='hinge':report(src)
        held=[report(src),report(src)]
        x,y=held
        r=Q(192,312)*x[0]+Q(120,312)*y[0]
        se=hypot(192*x[1],192*x[2],120*y[1],120*y[2])/312
        print('combined %.8f SE %.8f two_SE %.8f %.8f'%(r,se,r-2*se,r+2*se))
    assert next(src,None) is None
