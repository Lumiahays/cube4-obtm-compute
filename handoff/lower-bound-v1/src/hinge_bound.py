"""Integer lower bound on total hinge weight among legal states in J."""
from fractions import Fraction as Q
from math import factorial as fact, comb
from bridge_report import data,M,N

def compute():
    rows=iter(data('hinge.txt'))
    _,level,pre,n,chosen,simple=next(rows).split()
    n=int(n)
    assert n==48*6*comb(8,4)**3 and (int(level),int(pre))==(-925000,-705000)
    total=Q(fact(21)*int(simple),420)
    used=0
    for t in range(6,10):
        _,r,count,gap=next(rows).split()
        assert int(r)==t and 0<=int(count)<=int(gap)
        good=sum((-1)**k*comb(9,k)*comb(t,k)*fact(k)*2**k*fact(18-2*k)
                 for k in range(t+1))
        used+=int(count)
        total+=Q(good*int(gap),18)
    assert used<=int(chosen)*7980 and next(rows,None) is None
    count=N*288//(12144*M)
    corner=fact(7)*3**6
    assert count==n*fact(21)*corner
    lower=-((-total.numerator)//total.denominator)*corner
    print('cells',used,'unrestricted_gap_sum',simple)
    print('weight_lower',lower,'states',count,'mean_lower',Q(lower,count))
    print('mean_lower_floor_1e6',lower*10**6//count)
    # A quadratic minorant valid on the entire real line cannot help globally.
    _,cnt,lo,hi,s=data('tail.txt')[0].split()
    mu=Q(int(s),420*int(cnt))
    assert int(cnt)==n and mu>int(level)
    print('global_mean_score',mu,'mean_gap',int(level)-mu)
if __name__=='__main__':compute()
