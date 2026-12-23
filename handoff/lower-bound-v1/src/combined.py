"""Rigorous global volume bounds with eight-move rules and tracker overlap."""
from fractions import Fraction
from math import comb
from masks import M, capacity
from track import expanded, tracker
from verify import N, ROOT

def rows(name):
    return [list(map(int,line.split())) for line in (ROOT/'data'/name).read_text().splitlines()]

def exposures(trans,stages):
    # Enter the first marked occurrence after a surviving old prefix. Dropping
    # the two boundary restrictions and allowing any marked occurrence is safe.
    B=rows('trans8.txt')
    k=len(trans)
    assert len(B)==k and all(len(row)==k and min(row)>=0 and sum(row)<=3895688 for row in B)
    # P[i][v] counts concatenations of an old prefix of length i and an
    # eight-letter forbidden factor, ending in nonempty tracker state v.
    P=[[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in stages[:28]]
    # Propagate each marked concatenation through all internally normal suffixes.
    # j=9 means no previous letter (so no boundary test).
    valid=[[a for a in range(27) if j//3!=a//9 or j<a//3] for j in range(10)]
    curr=[[0]*10 for _ in range(k)]
    result=[[0]*k for _ in range(8)]
    for start in P:
        nxt=[[0]*10 for _ in range(k)]
        for s,counts in enumerate(curr):
            for j,x in enumerate(counts):
                if not x:continue
                for a in valid[j]:
                    v=trans[s][a]
                    if v>=0:nxt[v][a//3]+=x
        for s,x in enumerate(start):nxt[s][9]=x
        curr=nxt
        result.append([sum(v) for v in curr])
    return result

def calculate():
    states,trans=tracker(expanded())
    stages=[r[1:] for r in rows('track.txt')]
    loss=exposures(trans,stages)
    old=[r[1] for r in rows('protected.txt')[:36]]
    good=[r[1] for r in rows('depth8.txt')]
    assert len(good)==len(stages)==len(loss)==36
    assert good[:8]==old[:8] and old[8]-good[8]==3895688
    assert all(x<=y for x,y in zip(good,old))
    assert len(states)==202 and all(len(s) in (1,3) for s in states)
    totals=[0]*len(states)
    unit=N//M
    results=[]
    for d,row in enumerate(stages):
        totals=[t+max(0,x-y) for t,x,y in zip(totals,row,loss[d])]
        singles={next(iter(s)) for s,x in zip(states,totals)
                 if len(s)==1 and x>3*comb(16,8)*unit}
        extra=[s for s,x in zip(states,totals) if len(s)==3 and not s&singles and x>6*unit]
        take=sum(x for s,x in zip(states,totals) if s&singles or s in extra)
        allowed=capacity(singles)+6*len(extra)
        v=sum(good[:d+1])-take+allowed*unit
        assert 0<v<=sum(good[:d+1])
        if d>=31:
            print('radius',d,'raw',sum(good[:d+1]),'loss cap',sum(map(sum,loss[:d+1])),
                  'selected',take,'capacity',allowed,'upper',v,'ratio',v/N)
        results.append(v)
    p=1-Fraction(results[34],N)
    mean=35-Fraction(sum(results[:35]),N)
    print('distance >= 35',N-results[34],float(p))
    print('mean lower bound',float(mean))
    return p,mean,Fraction(results[35],N)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    p,mean,ratio=calculate()
    assert p>Fraction('0.90359147')
    assert mean>Fraction('34.89867194')
    assert ratio<Fraction('1.98929775')
