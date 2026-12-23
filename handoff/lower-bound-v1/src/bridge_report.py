"""Verify pair-moment bounds, controls and bridge estimates."""
from fractions import Fraction as Q
from statistics import mean,stdev
from math import sqrt
from itertools import permutations
from spectrum import geometry,A
from masks import M
from test_extensions import target_orbit
from verify import ROOT,N

def prepare():
    pts=list(permutations(range(24),3))
    idx={p:i for i,p in enumerate(pts)}
    print(len(pts),idx[0,2,8],idx[2,8,0])
    _,types,trans,_=geometry('CC')
    for f in trans:print(*f)
    for f in geometry('W')[2]:print(*(idx[f[i],f[j],f[k]] for i,j,k in pts))
    print(*(int(i//2==j//2) for i,j in types))

def data(file):
    return (ROOT/'data'/file).read_text().splitlines()

def wings():
    return {int(t[1]):int(t[t.index('count_each')+1]) for line in
            data('spectrum.txt') if (t:=line.split())[0]=='triple'}

def scale(d):
    return 16**max(0,d-11)

def moments(W):
    pairs,types,perms,_=geometry('CC')
    orbit=target_orbit()
    weights=[sum(any((x>>i)&(x>>j)&1 for x in s) for s in orbit) for i,j in pairs]
    assert sum(weights)==84*48 and sum(x*x for x in weights)==Q(185,6)*48**2
    init=[int(i//2==j//2) for i,j in types]
    v=[[0]*276 for _ in range(9)]
    err=[0]*9
    e=0
    g=init[:]
    for d in range(1,36):
        # Every entry counts at most one occurrence per word.
        assert sum(A[:d+1])<2**64*scale(d-1)
        sums=list(map(sum,zip(*v))) if d>1 else init
        w=[];er=[]
        loss=scale(d)-scale(d-1)
        for b in range(9):
            stop=b//3*3+3
            ok=[x-sum(t) for x,t in zip(sums,zip(*v[b:stop]))]
            a,c,f=perms[3*b:3*b+3]
            w.append([ok[i]+ok[j]+ok[k] for i,j,k in zip(a,c,f)])
            er.append(3*(sum(err)-sum(err[b:stop]))+loss)
        v=w;err=er
        e+=sum(err)+loss
        g=[x+sum(z) for x,z in zip(g,zip(*v))]
        mass=sum(A[:d+1])
        assert sum(g)==84*mass
        if d<34:continue
        r,*row=map(int,data('bridge-pairs.txt')[d-34].split())
        assert d==r and len(row)==276 and min(row)>=0
        num=[x*scale(d) for x in row]
        # Each centre slot belongs to a group of size eight in every word.
        for i in range(24):
            s=sum(x for pair,x in zip(pairs,num) if i in pair)
            assert s<=7*W[d]<=s+23*e
        assert sum(num)<=84*W[d]<=sum(num)+276*e
        base=Q(sum(x*y for x,y in zip(g,weights)),48*mass)
        lo=Q(sum(x*y for x,y in zip(num,weights)),48*W[d])
        hi=lo+Q(84*e,W[d])
        assert lo<hi<base<Q(84*7,23) and hi-lo<Q(1,10**7)
        print('pair_score',d,'raw',base,'conditional',lo,hi)
        print('pair_decimals',d,*(format(float(x),'.10f') for x in (base,lo,hi,base-hi,base-lo)))

def estimate(W):
    centers={int(t[1]):int(t[2]) for line in data('triple.txt')
             if (t:=line.split())[0]=='witness'}
    # Witness interval from check_joint.py, including its rounding allowance.
    e=q=r=0
    scale0=lambda i:16**max(0,i-13)
    raw={}
    for d in range(1,36):
        loss=scale0(d)-scale0(d-1)
        g=2*e+(scale0(d-1)>1)
        e,q,r=9*g+q+loss,27*g+r+loss,27*g+loss
        if d>=34:
            low=centers[d]*scale0(d)
            raw[d]=[Q(t*M,6*N) for t in (low,low+3*e+1)]
    rows=[list(map(int,x.split())) for x in data('bridge-samples.txt')]
    assert len(rows)==416
    for d in (34,35):
        mass=sum(A[:d+1])
        center=float(sum(raw[d])/2)
        wing=W[d]*12144/N
        independent=center*W[d]*12144/mass
        print('radius',d,'states_per_cycle',N*288//(M*12144),'center',format(center,'.9f'),
              'wing',format(wing,'.9f'),'independent',format(independent,'.9f'))
        for mode,l,h in [(0,8,24),(1,8,72),(1,72,200),(1,8,200)]:
            values=[]
            for m,t,j,seed,k,i,b,L,R,c in rows:
                if (m,t)!=(mode,d) or not l<=j<h:continue
                assert seed==m*1000000+d*10000+j and k==18 and 0<=b<9
                assert 0<=i<(12144 if m else 1) and (L,R)==(524288,65536)
                assert j==l+len(values) and 0<=c<=L*R
                values.append(c)
            assert len(values)==h-l
            norm=(wing if mode else (mass-1)/N)*M/(288*L*R)
            ref=independent if mode else center
            est=norm*mean(values)
            se=norm*stdev(values)/sqrt(len(values))
            print('bridge' if mode else 'control',d,l,h,'hits',sum(values),
                  'ratio',format(est,'.8f'),'SE',format(se,'.8f'),
                  'relative',format(est/ref,'.8f'),'relative_SE',format(se/ref,'.8f'),
                  'two_SE',format(est-2*se,'.8f'),format(est+2*se,'.8f'))

if __name__=='__main__':
    assert N*288%(M*12144)==0
    W=wings()
    moments(W)
    estimate(W)
