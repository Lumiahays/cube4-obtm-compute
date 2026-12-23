"""Optimise the union of tracked endpoint sets using actual final survivors."""
from fractions import Fraction
from math import comb
from masks import M, capacity
from track import expanded, tracker
from verify import N, ROOT

def calculate():
    states,_=tracker(expanded())
    assert len(states)==202 and all(len(s) in (1,3) for s in states)
    stages=(ROOT/'data/track.txt').read_text().splitlines()
    counts=[int(l.split()[1]) for l in
            (ROOT/'data/protected.txt').read_text().splitlines()[:36]]
    assert N%M==0 and len(stages)==36
    unit=N//M
    totals=[0]*len(states)
    result=[]
    for d,line in enumerate(stages):
        ix,*val=map(int,line.split())
        assert ix==d and len(val)==len(states) and min(val)>=0 and sum(val)<=counts[d]
        totals=[x+y for x,y in zip(totals,val)]
        singles={next(iter(s)) for s,x in zip(states,totals)
                 if len(s)==1 and x>3*comb(16,8)*unit}
        extra=[s for s,x in zip(states,totals) if len(s)==3 and not s&singles and x>6*unit]
        take=sum(x for s,x in zip(states,totals) if s&singles or s in extra)
        allowed=capacity(singles)+6*len(extra)
        v=sum(counts[:d+1])-take+allowed*unit
        assert 0<v<=sum(counts[:d+1])
        if d>=30:
            print('d',d,'singles',len(singles),'triples',len(extra),'capacity',allowed,
                  'words',take,'upper',v,'ratio',v/N)
        result.append(v)
    tail=1-Fraction(result[34],N)
    mean=35-Fraction(sum(result[:35]),N)
    print('distance >= 35',N-result[34],float(tail))
    print('mean lower bound',float(mean))
    return tail,mean,Fraction(result[35],N)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    p,mean,u=calculate()
    assert p>Fraction("0.90341265")
    assert mean>Fraction("34.89848434")
    assert u<Fraction("1.99311179")
