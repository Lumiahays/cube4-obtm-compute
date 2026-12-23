"""Bounds for a feasibility construction preserving the centre and wing margins."""
from fractions import Fraction as Q
from math import factorial as fact,comb
from itertools import product,combinations
from bridge_report import data,scale,wings,N,M
from verify import baseline

def odd_edges():
    G=M//6
    K=12144
    assert N%(G*K)==0
    U=N//(G*K)
    W=wings()[35]
    # Reproduce the coordinatewise error bound in bridge_report.
    err=[0]*9
    e=0
    for d in range(1,36):
        loss=scale(d)-scale(d-1)
        err=[3*(sum(err)-sum(err[b:b//3*3+3]))+loss for b in range(9)]
        e+=sum(err)+loss
    d,*v=map(int,data('bridge-pairs.txt')[1].split())
    assert d==35 and len(v)==276
    v=[s*scale(d) for s in v]
    lo=Q(min(v),W);hi=Q(max(v)+e,W)
    # Force six of the twelve matching edges in a partition into three eights.
    total=same=0
    for a in product(range(5),repeat=3):
        if sum(a)!=6:continue
        k=fact(6)*fact(12)
        for h in a:k//=fact(h)*fact(8-2*h)
        total+=k
        same+=k*sum(comb(8-2*h,2) for h in a)
    assert total%6==0
    B=total//6
    p=(1+Q(same,total*comb(12,2)))/2
    u=(7-p)/22
    beta=p-u
    r=Q(12,25)
    def mapped(y):return Q(1,23)+(y-Q(7,23))/(r*beta)
    low=mapped(lo);high=mapped(hi)
    assert 0<Q(9,1000)<low<high<Q(112,1000)
    print('G',G,'K',K,'U',U,'B',B,'paired',p,'beta',beta)
    print('pair_prob',lo,hi,'error',e)
    print('matching_range',float(low),float(high))
    for s in range(3,13,2):
        lower=max(s*(24-s)*low,s*(1-(s-1)*high))
        assert lower>1
        print('odd',s,'lower',float(lower))
    # All ordered triples have at least W words (spectrum.triple).
    assert 10*K*W>19*N
    minimum=next(int(a[2]) for line in data('triple.txt')
                 if (a:=line.split())[:2]==['minimum','35'])*16**(35-13)
    assert 10*minimum>17*U*K
    reserve=6000*G
    bottom=(1-r)*W/G-reserve
    top=((1-r)/G+r/B)*W+reserve
    assert bottom>U and 2*top+(K-2)*U<minimum
    print('special_min_ratio',float(bottom/U),'special_max_ratio',float(top/U))
    print('row_required',float((2*top+(K-2)*U)/(K*U)),'row_available',float(Q(minimum,K*U)))
    # Even an aggregate deletion count for the global face automaton can
    # be met after reserving one representative per state.
    A=sum(baseline(35))
    kept=sum(int(line.split()[2]) for line in data('face-counts.txt'))
    assert N<kept<A
    print('aggregate',A,kept,N)

def trade_check():
    # Test the four-index trade for a canonical ordering.
    x=[0,1,0,2]+[0]*6+[1]*7+[2]*7
    assert all(x.count(i)==8 for i in range(3))
    diff={}
    for s,t in product(range(2),repeat=2):
        y=x[:]
        if s:y[0],y[1]=y[1],y[0]
        if t:y[2],y[3]=y[3],y[2]
        for e in combinations(range(24),2):
            diff[e]=diff.get(e,0)+(-1)**(s+t)*(y[e[0]]==y[e[1]])
    assert {e:v for e,v in diff.items() if v}=={(0,2):1,(1,3):1,(0,3):-1,(1,2):-1}

if __name__=='__main__':
    trade_check()
    odd_edges()
