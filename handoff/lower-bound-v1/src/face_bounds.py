"""Bound the global volume after face-dependent exclusions and capacity losses."""
from collections import Counter
from fractions import Fraction as Q
from math import comb
from combined import M,N,rows,capacity,expanded,tracker,exposures
from face_check import read, ROOT

def overlap(trans,patterns):
    # Until the first width-two turn every tracked set stays in the
    # original triple. Ignore all old forbidden factors for an upper bound.
    legal=[[a for a in range(27) if h//3!=a//9 or h<a//3] for h in range(10)]
    outer=[a for a in range(27) if a//3%3!=1]
    assert len(outer)==18 and all(trans[0][a]==0 for a in outer)
    leads=[[0]*9+[1]]
    for d in range(35):
        curr=[0]*10
        for h,m in enumerate(leads[-1]):
            for a in outer:
                if a in legal[h]:curr[a//3]+=m
        leads.append(curr)
    endings=Counter()
    for w,r in patterns:
        s=0
        for c in w:
            s=trans[s][ord(c)-97]
            if s<0:break
        if s>=0:endings[len(w),ord(w[0])-97,(ord(w[-1])-97)//3,s]+=1
    out=[]
    active=[[0]*9 for _ in trans]
    for d in range(36):
        new=[[0]*9 for _ in trans]
        for s,row in enumerate(active):
            for h,m in enumerate(row):
                if not m:continue
                for a in legal[h]:
                    v=trans[s][a]
                    if v>=0:new[v][a//3]+=m
        for (n,first,last,s),num in endings.items():
            if n<=d:
                new[s][last]+=num*sum(m for h,m in enumerate(leads[d-n]) if first in legal[h])
        out.append(list(map(sum,new)))
        active=new
    return out

def volume(states,total,raw):
    u=N//M
    singles={next(iter(s)) for s,x in zip(states,total) if len(s)==1 and x>3*comb(16,8)*u}
    extra={s for s,x in zip(states,total) if len(s)==3 and not s&singles and x>6*u}
    used=sum(x for x,s in zip(total,states) if s&singles or s in extra)
    size=capacity(singles)+6*len(extra)
    return raw-used+size*u,used,size

def calculate():
    states,trans=tracker(expanded())
    rules=read()
    counts=rows('face-counts.txt')
    assert [r[:2] for r in counts]==rows('depth8.txt')
    assert counts[5][1]-counts[5][2]==804
    assert all(0<y<=x for _,x,y in counts) and len(counts)==36
    prior={int(a[1]):int(a[12]) for s in (ROOT/'data/combined.txt').read_text().splitlines()
           if (a:=s.split())[0]=='radius'}
    tracked=[r[1:] for r in rows('track.txt')]
    lost=exposures(trans,tracked)
    more=overlap(trans,rules)
    a=[0]*len(states);b=a.copy()
    values=[]
    for d,row in enumerate(tracked):
        a=[t+max(0,x-y) for t,x,y in zip(a,row,lost[d])]
        b=[t+max(0,x-y-z) for t,x,y,z in zip(b,row,lost[d],more[d])]
        raw=sum(w for _,w,_ in counts[:d+1])
        new=sum(w for _,_,w in counts[:d+1])
        old=volume(states,a,raw)[0]
        if d in prior:assert old==prior[d]
        v,used,size=volume(states,b,new)
        assert 0<v<=new
        values.append(min(old,v))
        print('radius',d,'raw reduction',raw-new,'overlap cap',sum(map(sum,more[:d+1])),
              'selected',used,'capacity',size,'upper',values[-1],'gain',old-values[-1])
    p=1-Q(values[34],N);mean=35-Q(sum(values[:35]),N);ratio=Q(values[35],N)
    print('tail',p,float(p))
    print('mean',mean,float(mean))
    print('ratio',ratio,float(ratio))
    return p,mean,ratio

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    p,mean,ratio=calculate()
    assert p>Q('0.903680625') and mean>Q('34.89876565')
    assert ratio<Q('1.98746651')
