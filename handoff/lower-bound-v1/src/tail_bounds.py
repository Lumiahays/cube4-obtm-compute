"""Deterministic bounds for the fixed low-score event. No samples used."""
from fractions import Fraction as Q
from math import factorial,comb
from rearrange import distributions,lines,A,M,N

def states():
    rows=iter(lines('tail.txt'))
    _,num,lo,hi,total=next(rows).split()
    n=int(num)
    assert n==48*6*comb(8,4)**3 and int(lo)>-997483*420
    print('mean_range',Q(int(lo),420),Q(int(hi),420),'overall',Q(int(total),420*n))
    _,cut,take,cells=next(rows).split()
    assert int(take)<=n and int(cells)<=int(take)*7980
    value=groups=0
    for t in range(6,10):
        _,b,count,hits,lower=next(rows).split()
        # Independently count bijections by inclusion-exclusion.
        good=sum((-1)**k*comb(t,k)*comb(9,k)*factorial(k)*2**k*factorial(18-2*k)
                 for k in range(t+1))
        assert t==int(b) and good==int(count) and 0<=int(lower)<=int(hits)*good
        value+=int(lower)
        groups+=int(hits)
    assert next(rows)==f'total {value}' and groups==int(cells)
    corner=factorial(7)*3**6
    base=N*288//(M*12144)
    assert base==n*factorial(21)*corner
    bound=value*corner
    print('states',bound,'out_of',base,'fraction',Q(bound,base),float(bound/base))
    return bound,base

def sorted_budget(rows,bins,alpha):
    # Coefficients are stored with the common multiplier 1000000.
    coeff=[(m*1000000-alpha*n,h*6) for n,m,h in rows]
    coeff.append((0,M-sum(k for x,k in coeff)))
    assert coeff[-1][1]>=0
    remaining=0;out=0
    it=iter(bins)
    for v,n in sorted(coeff):
        while n:
            if not remaining:lo,hi,remaining=next(it)
            t=min(remaining,n)
            out+=v*(hi if v>0 else lo)*t
            remaining-=t;n-=t
    assert not remaining and next(it,None) is None
    return out

def words(bound,base):
    bw=distributions(True)
    witness={int(t[1]):int(t[2]) for line in lines('triple.txt') if (t:=line.split())[0]=='witness'}
    assert not any(witness[d] for d in range(1,9))
    e=q=r=0
    for d in range(1,36):
        scale=16**max(0,d-13);old=16**max(0,d-14);loss=scale-old
        g=2*e+int(old>1)
        e,q,r=9*g+q+loss,27*g+r+loss,27*g+loss
    high=48*(witness[35]*scale+3*e+1)
    hist={d:[] for d in (6,7,8)}
    for line in lines('tail-prefix.txt'):
        d,n,m,h=map(int,line.split())
        assert 0<m<=n<=6072*m and h>0
        hist[d].append((n,m,h))
    # Bin counts for other-axis nonempty suffixes omit the empty word;
    # no prefix through depth 8 can be in the desired centre orbit.
    checks=[A[6]//3,18*(A[5]+A[4]),18*A[5]]
    floor=0;mass=sum(A[:6])
    for d,c in zip(hist,checks):
        a=sum(n*h for n,m,h in hist[d])
        m=sum(m*h for n,m,h in hist[d])
        assert c==a
        mass+=3*a*(1+2*sum(A[1:36-d])//3)
        floor+=3*m*bw[35-d][0][0]
        print('prefix',d,'total',a,'two_directions',m)
    assert mass==sum(A)
    def budget(alpha):
        excess=sum(sorted_budget(rows,bw[35-d],alpha) for d,rows in hist.items())
        # Three axes, six labels per partition, two equal cycle counts.
        return (alpha*high*2+excess)//4000000
    alpha=0
    for step in (100000,10000,1000,100,10,1):
        alpha=min(range(max(0,alpha-10*step),alpha+10*step+1,step),key=budget)
    b=budget(alpha)
    print('center_only',high,'plain',budget(0),'alpha_millionths',alpha)
    print('words_upper',b,'relative_to_joint',b/base,'relative_to_low_bound',b/bound)
    print('cap_method_floor',Q(floor,2*base),floor/(2*base))
    assert floor<=2*b<=high
if __name__=='__main__':words(*states())
