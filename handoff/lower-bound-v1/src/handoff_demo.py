"""Exact toy control. These fabricated counts are not observations of a cube."""
from itertools import permutations
from fractions import Fraction as Q

def layers(n,p):
    # Dot product = sum of nested level-set masses times successive gaps.
    last=0
    value=0
    for t in sorted(set(p)):
        value+=(t-last)*sum(m for m,x in zip(n,p) if x>=t)
        last=t
    return value

def group_cost(n,p,groups):
    # Given only a total per cell and no upper cap per endpoint,
    # all mass in each cell can be placed at its highest weight.
    assert sorted(i for cell in groups for i in cell)==list(range(len(n)))
    return sum(sum(n[i] for i in cell)*max(p[i] for i in cell) for cell in groups)

def main():
    p=(0,1,3,8)
    n=(7,3,2,0)
    cov=Q(layers(n,p),4)-Q(sum(n)*sum(p),16)
    assert all(layers(a,p)==sum(x*y for x,y in zip(a,p)) for a in permutations(n))
    coarse=group_cost(n,p,[[0,1,2,3]])
    split=group_cost(n,p,[[0,1],[2,3]])
    fine=group_cost(n,p,[[0],[1],[2],[3]])
    assert (coarse,split,fine)==(96,26,9) and cov==Q(-27,4)
    assert fine<sum(p) and layers(n[::-1],p)>sum(p)
    print('TOY ONLY | threshold',sum(p),'| certified upper bounds',coarse,split,fine)
    print('same marginals, different alignment',layers(n,p),layers(n[::-1],p))
if __name__=='__main__':main()
