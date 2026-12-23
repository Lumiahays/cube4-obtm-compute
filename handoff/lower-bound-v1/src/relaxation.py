"""Exhibit feasible responses for all scalar suffix expansions, at any depth."""
from bisect import bisect_right
from fractions import Fraction
from forest import Forest,M,N,ORBIT,P,lines,scale

def top_lower(f,m):
    # Lower, not upper, bounds on the true sum of the largest m entries.
    if m==M:return f.total
    i=bisect_right(f.ranks,m)-1
    part=m-f.ranks[i]
    lo,hi,_=f.bins[i]
    return max(f.low[i]+part*lo, f.total-f.high[-1]+f.high[i]+part*hi,
               Fraction(m*f.total,M))

def ceiling(tree,k,reverse):
    total=6*tree.h[k]
    def tail(m):
        # The exact top profiles may replace the histogram bounds in
        # any candidate method. This lower estimate works for either.
        num,den=m,M
        for t in range(k-2):
            f=tree.fw[t]
            q=top_lower(f,m)
            if t==0 or q*den<num*f.total:
                if isinstance(q,Fraction):
                    num,den=q.numerator,q.denominator*f.total
                else:num,den=q,f.total
        assert num*M>=m*den and num<=den
        return total-total*num//den
    bound=tail(M-ORBIT)
    rank=prev=0
    for _,hi,count in reverse:
        assert hi>=prev
        bound+=(hi-prev)*tail(rank)
        rank+=count
        prev=hi
    assert not reverse or rank==M
    return bound

def compute():
    tree=Forest()
    for t,f in tree.fw.items():
        if t:
            assert f.total==sum(P[j]*tree.fw[t-j].total for j in (1,2,3) if j<=t)
    bw=[list(map(int,row.split())) for row in lines('backward.txt')[1:]]
    dots={(int(d),int(k)):6*int(dot)*scale(int(d)-int(k))
          for _,d,k,_,dot in (s.split() for s in lines('coupled.txt')[5:])}
    err=[0]
    e=q=r=0
    for d in range(1,36):
        g=2*e+int(scale(d-1)>1)
        delta=scale(d)-scale(d-1)
        e,q,r=q+9*g+delta,r+27*g+delta,27*g+delta
        err.append(e)
        if d<34:continue
        total=0
        for k in range(3,d+1):
            n=d-k
            cap=ceiling(tree,k,tree.rev.get(n,[]))
            if k<=7:
                cap=max(cap,dots[d,k]+6*tree.h[k]*(2*err[n]+1))
            assert cap>=tree.deduction(d,k)
            print('cut',d,k,'ceiling',cap)
            total+=cap
        raw=bw[d-1][-1]*scale(d)
        ratio=Fraction((6*raw-total)*M,6*ORBIT*N)
        print('radius',d,'upper on deduction',total)
        print('method floor',ratio,float(ratio))
        assert ratio>Fraction({34:'0.07371312',35:'1.56952388'}[d])

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    compute()
