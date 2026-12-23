"""Aggregate the certified ratio bounds, including the optimal charged atom."""
from fractions import Fraction as Q
from bridge_report import data
from sos import mass,loss,N

def report():
    lines=iter(data('sos-atoms.txt'))
    assert next(lines)==f'total {mass} charged {loss} states {N}'
    ratios={}
    for s in ('CC','CW','CK','WW','WK','KK'):
        t,x,y,i,h,j,g,_,lo=next(lines).split()
        assert s==t and int(x)*10**9//int(y)==int(lo)
        ratios[t]=Q(int(x),int(y))
        print(t,'floor_1e9',lo)
    assert next(lines,None) is None
    a,dim,b,p=data('sos-check.txt')[0].split()
    assert (a,dim,b)==('positive','779','min_scaled_pivot') and int(p)>0
    c=min(ratios.values())
    assert Q(157,100)<c==ratios['WW']<Q(162,100)
    print('squares_strict',Q(162,100),'min_pivot',p)
    print('charged_cone_min',c)
if __name__=='__main__':report()
