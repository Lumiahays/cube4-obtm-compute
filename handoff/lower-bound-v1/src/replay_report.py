"""Recompute empirical ratios and group-level standard errors from saved rows."""
from collections import Counter
from fractions import Fraction as Q
from statistics import mean,stdev
from math import factorial,comb,perm,sqrt,hypot
from bridge_report import data,wings,N,M
from verify import slots,action,ALPHABET
from face_check import read
from test_extensions import target_orbit
from spectrum import pieces

W=wings()
def split_probability():
    # Exclude three specified companion slots and any reunion of the other
    # nine disjoint pairs on the nine unoccupied edges.
    ct=sum((-1)**(i+j)*comb(3,i)*comb(9,j)*perm(9,j)*2**j*factorial(21-i-2*j)
           for i in range(4) for j in range(10))
    assert ct==30130773644374179840
    return Q(ct,factorial(21))

def verify_late(examples):
    points=list(slots())
    ident=bytes(range(96))
    tr={c:bytes.maketrans(ident,bytes(points.index(action(m,s)) for s in points))
        for m,c in enumerate(ALPHABET)}
    def net(w):
        v=ident
        for c in w:v=v.translate(tr[c])
        return v
    centers=[i for i,(p,a) in enumerate(points) if sum(abs(x)==3 for x in p)==1]
    wing=[p for p,_ in pieces('W')]
    orbit=target_orbit()
    labels=bytearray(ident)
    for i in centers:
        p,a=points[i]
        labels[i]=96+2*a+(p[a]>0)
    def visible(v):
        out=bytearray(96)
        for i,j in enumerate(v):out[j]=labels[i]
        return out
    face=dict(read())
    for d,j,h,f,w,i,k,r in examples:
        assert f in (5,6) and len(w)<=d and 0<=i<=len(w)-k
        l=w[i:i+k]
        assert (len(r),r)<(len(l),l) and net(l)!=net(r)
        assert (face.get(l)==r)==(f==5)
        v=net(w)
        assert visible(v)==visible(net(w[:i]+r+w[i+k:]))
        x=tuple(sorted(sum(1<<centers.index(v[a]) for a in centers if (labels[a]-96)//2==t)
                       for t in range(3)))
        assert x in orbit
        for a,b in zip((0,2,8),(2,8,0)):
            m=next(q for q,(p,_) in enumerate(points) if p==wing[a])
            assert points[v[m]][0]==wing[b]

def load(path):
    rows={};examples=[];fixed={}
    for line in data(path):
        op,d,j,*t=line.split()
        key=int(d),int(j)
        if op=='sample':
            assert key not in rows and len(t[-1])==64
            a=tuple(map(int,t[:-1]))
            assert len(a)==12 and min(a)>=0 and a[0]==sum(a[1:8])
            assert max(a[8:10])<=a[0]-a[1] and a[11]<=min(a[1],a[10])
            rows[key]=a
        elif op=='fixed':
            assert key not in fixed
            fixed[key]=tuple(map(int,t))
        else:
            assert op=='witness'
            h,f,w,i,k,r=t
            examples.append((*key,int(h),int(f),w,int(i),int(k),r))
    verify_late(examples)
    count=Counter((d,j,f) for d,j,h,f,*_ in examples)
    assert len(set(e[:3] for e in examples))==len(examples)
    for (d,j),a in rows.items():
        for f in (5,6):assert a[f+1]==count[d,j,f]
    return rows,fixed

def report(name,d,v,p=1,ref=0):
    factor=W[d]*12144*M/(N*288*2**35*float(p))
    x=mean(v)*factor
    err=stdev(v)*factor/sqrt(len(v))
    if ref:err=hypot(err,x*sqrt((1-p)/(ref*p)))
    print(d,name,'n',len(v),'hits',sum(v),'ratio',format(x,'.8f'),
          'SE',format(err,'.8f'),'two_SE',format(x-2*err,'.8f'),format(x+2*err,'.8f'))

def run(fresh=False):
    p=split_probability()
    print('split',p,float(p))
    rows,fixed=load('validation-results.txt' if fresh else 'replay-results.txt')
    if fresh:
        assert set(rows)==set(fixed)=={(35,j) for j in range(200,392)}
        score=data('reference-fresh.txt')
    else:
        old={(int(t[1]),int(t[2])):int(t[-1]) for line in data('bridge-samples.txt')
             if (t:=line.split())[0]=='1'}
        assert not fixed and {k:x[0] for k,x in rows.items()}==old
        score=data('score-hits.txt')
        for line in score[2:]:
            d,j,*x=map(int,line.split())
            assert (d,j) not in fixed
            fixed[d,j]=x
        assert set(rows)==set(fixed)
    assert score[0]=='cuts -997483 -897869 -840146 -611638'
    n,*refs=map(int,score[1].split()[1:])
    assert n==(5000000 if fresh else 2000000)
    for d in sorted(set(k[0] for k in rows)):
        ids=sorted(k for k in rows if k[0]==d)
        a=[rows[k] for k in ids]
        assert len(a)==192
        print('totals',d,*map(sum,zip(*a)))
        report('raw',d,[x[0] for x in a])
        for t in range(1,7):report('stage'+str(t),d,[x[0]-sum(x[2:t+2]) for x in a])
        report('separated_raw',d,[x[10] for x in a],p)
        report('separated_kept',d,[x[11] for x in a],p)
        for i,v in enumerate(refs[:1] if fresh else refs):
            name='cut'+str(i+1)
            print('reference',d,name,v,n)
            for off in (0,1):
                y=[fixed[k][2*i+off] for k in ids]
                assert all(0<=z<=x[off] for z,x in zip(y,a))
                report(name+('_kept' if off else '_raw'),d,y,v/n,n)
if __name__=='__main__':
    run()
    print('independent replication')
    run(True)
