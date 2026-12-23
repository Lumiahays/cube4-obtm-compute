"""Independent checks on the reverse walk, the pair statistic and rank witnesses."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb
from pair_moments import axial,diagonal,pairs,moments
from masks import moves
from test_extensions import target_orbit
from tilted import Adaptive,M,ORBIT,tables,unit,errors,lines,Supports

selected=set(axial)-set(diagonal)

def feature_distribution():
    # Count labelled colourings on three independent K_8 minus a matching.
    # The matching is put on consecutive vertices in this calculation.
    local=Counter()
    for v in product(range(3),repeat=8):
        a,b,c=map(v.count,range(3))
        g=sum(comb(z,2) for z in (a,b,c))-sum(v[i]==v[i+1] for i in (0,2,4,6))
        local[a,b,c,g]+=1
    assert min(x[-1] for x in local)==4
    dp={(0,0,0,0):1}
    for _ in range(3):
        nxt=Counter()
        for (a,b,c,g),x in dp.items():
            for (u,v,w,h),y in local.items():
                if max(a+u,b+v,c+w)<=8:
                    nxt[a+u,b+v,c+w,g+h]+=x*y
        dp=nxt
    result={g:v for (a,b,c,g),v in dp.items()}
    assert sum(result.values())==M and result[72]==6
    return result

def reverse_moments():
    # Follow the actual two-bit masks using all 27 letters, starting at O.
    orbit=target_orbit()
    masks=[(1<<i)|(1<<j) for i,j in pairs]
    def match(s,e):
        return any((e&c)==e for c in s)
    chosen=[masks[i] for i,p in enumerate(pairs) if p in selected]
    assert len(chosen)==72 and len(orbit)*6==ORBIT
    assert all(sum(match(s,e) for e in chosen)==12 for s in orbit)
    perms=[[masks.index(f(x)) for x in masks] for f in moves]
    v=[6*sum(match(s,e) for s in orbit) for e in masks]
    f={27:v}
    total=0
    for _ in range(27):
        nxt=[[0]*276 for _ in range(27)]
        for a,p in enumerate(perms):
            allowed=[v for j,v in f.items() if j//9!=a//9 or j//3<a//3]
            for i,x in enumerate(zip(*allowed)):
                nxt[a][p[i]]=sum(x)
        f=dict(enumerate(nxt))
        total+=sum(sum(f[j][i] for j in range(18)) for i,p in enumerate(pairs) if p in selected)
        yield total

def check():
    hist=tables()
    expected=feature_distribution()
    err=errors(unit)
    for n,v in enumerate(reverse_moments(),1):
        marginal=Counter()
        low=high=0
        for price,g,count in hist[n]:
            marginal[g]+=count
            hi=price+(1<<max(0,price.bit_length()-9))-1
            low+=g*count*price*unit(n)
            high+=g*count*(hi*unit(n)+2*err[n])
        assert dict(marginal)==expected and low<=v<=high
    print('All 27 reverse layers agree with the independent feature distribution and two-slot walk.')
    tree=Adaptive()
    ranges=moments(tree)
    direct=[list(map(int,line.split())) for line in lines('check-spatial.txt')]
    assert [r[0] for r in direct]==list(range(3,8))
    for k,h,value in direct:
        assert tree.h[k]==h and ranges[k]==(value,value)
    print('Direct first-hit moments agree through length 7.')
    for k in (8,14,20,26,35):
        cap=Supports(tree,k,32)
        for i,(a,b) in enumerate(zip(cap.x,cap.x[1:])):
            for r in (a,(a+b)//2):
                exact=tree.cap(k,r)
                assert cap.upper(r)>=exact
                assert Q(cap.y[i]*(b-r)+cap.y[i+1]*(r-a),b-a)<=exact
    print('Independent chord and supporting-line comparisons passed.')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    check()
