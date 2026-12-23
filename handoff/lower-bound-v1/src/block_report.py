"""Exact denominator and inequality checks. Numerator rows are sampled, not exhaustive."""
from fractions import Fraction as Q
from math import comb,factorial,isqrt,sqrt
from statistics import stdev
from poly import scale
from bridge_report import N,M,ROOT
import sys

H=10000
T=7500
unit=2**24
budget=4096*unit
R=2**16
J=N*288//(12144*M)
spec={'train':(8,200,1),'val':(200,392,1),'fresh':(392,512,1),'repeat':(0,96,8)}

def collect(name):
    lo,hi,pairs=spec[name]
    row={i:[0]*13 for i in range(lo,hi)}
    scores={}
    if name!='repeat':
        for l in (ROOT/f'build/{name}-s.txt').read_text().splitlines():
            i,*s=map(int,l.split())
            scores[i]=s
    with open(ROOT/f'build/band-{name}.txt') as src:
        for l in src:
            i,c,w,m,y,den,idx=map(int,l.split())
            r=row[i]
            s=c+w+m
            if scores:assert s==scores[i][r[0]]
            x=-925000-s
            b=(c+925000)//H+w//H+m//H
            assert -H*b-3*(H-1)<=x<=-H*b
            assert 0<=idx<4096 and 0<=y<=budget
            r[0]+=1
            r[1]+=x
            r[2]+=x*x
            r[3]+=max(x,0)
            r[4]+=y
            r[5]=max(y,r[5])
            r[6]+=x>0
            r[7]+=b in (-1,-2)
            fallback=not idx and not den
            r[8]+=fallback
            if b>=0:assert x<=0 and y==budget*int(fallback)
            if fallback:
                assert x<=0 and y==budget
                r[9]+=budget*R
            if b>=0:continue
            if den==0:
                assert x<=0 and y==budget*int(fallback)
                continue
            assert den>=max(0,x) and abs(y*den-budget*max(x,0))<den
            a=(budget*R+den-1)//den
            r[9]+=R
            if b<=-3:
                assert x>0 and y*R<=a*x+R
                r[9]+=a*x
            else:
                assert 4*T*y*R<=4*T*R+a*(x+T)**2
                r[10]+=a;r[11]+=a*x;r[12]+=a*x*x
    for i,r in row.items():
        if scores:assert len(scores[i])==r[0]
        print(name,i,*r)

def majorant(v):
    p,a,b,c=v[9:13]
    return Q(4*T*p+a*T*T+2*T*b+c,4*T*R)

def report(name,rows,pairs):
    n=len(rows)
    factor=scale/(unit*pairs)
    sums=list(map(sum,zip(*rows)))
    k,x,x2,hinge,w,_,pos,band,fb,p,a,b,c=sums
    assert x*x<=k*x2 and b*b<=a*c
    simple=Q(x+isqrt(k*x2),2*hinge)
    print(name,'groups',n,'kept',k,'positive',pos,'band',band,'fallback',fb)
    print('unblocked_moment_inflation_floor_1e6',int(simple*10**6),
          'max_share %.8f'%(max(v[5] for v in rows)/w))
    assert sum(v[9] for v in rows)==p
    for label,fn in [('weight',lambda v:v[4]),('quadratic',majorant),
                     ('P_only',lambda v:Q(v[9],R)),
                     ('boundary',lambda v:majorant(v)-Q(v[9],R))]:
        z=[fn(r) for r in rows]
        assert all(majorant(r)>=r[4] for r in rows)
        est=float(factor*sum(z)/n)
        se=float(factor)*stdev(z)/sqrt(n)
        print(label,'estimate %.8f SE %.8f two_SE %.8f %.8f'%(est,se,est-2*se,est+2*se))
    # Upward rounding of the plug-in statistic, without a population guarantee.
    upper=factor*Q(2*p+b+isqrt(a*c)+1,2*R*n)
    print('optimal_sample_ceil_1e9',-(-upper*10**9//1))

def verify():
    nc=48*factorial(3)*comb(8,4)**3
    nw=factorial(21)
    assert nc%64==nw%64==0 and J==nc*nw*factorial(7)*3**6
    print('centres',nc,'wings',nw,'J',J,'denominator',unit*J)
    print('threshold',2*R*unit*J,'fixed_threshold',4*T*R*unit*J)
    src=iter((ROOT/'data/block-rows.txt').read_text().splitlines())
    groups={}
    for name,(lo,hi,pairs) in spec.items():
        rows=[]
        for i in range(lo,hi):
            batch,idx,*t=next(src).split()
            assert (batch,int(idx))==(name,i)
            v=list(map(int,t))
            assert len(v)==13 and 0<=v[5]<=min(budget,v[4])
            assert 0<=v[6]<=v[0] and 0<=v[7]<=v[0] and 0<=v[8]<=v[0]
            assert v[11]*v[11]<=v[10]*v[12]
            rows.append(v)
        groups[name]=rows
        report(name,rows,pairs)
    assert next(src,None) is None
    report('old_pooled',groups['train']+groups['val']+groups['fresh'],1)
    from replay_report import load
    audit,fixed=load('block-audit.txt')
    assert set(audit)==set(fixed)=={(35,i) for i in range(96)}
    for i,v in enumerate(groups['repeat']):
        assert v[0]==audit[35,i][1]
    print('new_hits',sum(v[0] for v in audit.values()),'kept',sum(v[1] for v in audit.values()))
if __name__=='__main__':
    if sys.argv[1:]==['collect']:
        for name in spec:collect(name)
    else:verify()
