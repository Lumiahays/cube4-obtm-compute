"""Rearrangement bounds for first forbidden prefixes. All proof arithmetic is integral."""
from bisect import bisect_right
from fractions import Fraction
from renewal import M, N, ROOT, baseline, first_bad

A=baseline(35)
ORBIT=288
def lines(name):
    return (ROOT/'data'/name).read_text().splitlines()

def interval(j):
    # Left and right integer endpoints of the compressed bin.
    assert j>=0
    shift=max(0,j//128-1)
    start=(j-128*shift)<<shift
    return start,start+(1<<shift)-1

class Envelope:
    """Upper bound for the sum on any m positions, from a sorted histogram."""
    def __init__(self,bins,total):
        self.ranks=[0]
        self.low=[0]
        self.high=[0]
        self.bins=bins[::-1]
        self.total=total
        for lo,hi,num in self.bins:
            self.ranks.append(self.ranks[-1]+num)
            self.low.append(self.low[-1]+lo*num)
            self.high.append(self.high[-1]+hi*num)
        assert self.ranks[-1]==M and self.low[-1]<=total<=self.high[-1]
    def top(self,m):
        if m==M:return self.total
        i=bisect_right(self.ranks,m)-1
        lo,hi,_=self.bins[i]
        r=m-self.ranks[i]
        return min(self.high[i]+r*hi,self.total-self.low[-1]+self.low[i]+r*lo)

def distributions(reverse):
    fw=[int(p[2]) for p in map(str.split,lines('triple.txt')) if p[0]=='witness']
    bw=[list(map(int,s.split())) for s in lines('backward.txt')[1:]]
    hist=lines('reverse-hist.txt' if reverse else 'forward-hist.txt')
    assert len(hist)==32
    out={}
    e=q=r=0
    last=last_error=0
    ce=cq=cr=0
    for d,line in enumerate(hist,1):
        level,probe,*entries=line.split()
        assert int(level)==d
        s=16**max(0,d-13)
        old=16**max(0,d-14)
        g=2*e+int(reverse and old>1)
        e,q,r=9*g+q+s-old,27*g+r+s-old,27*g+s-old
        bins=[]
        for pair in entries:
            code,count=map(int,pair.split(':'))
            assert count>0 and count%64==0
            lo,hi=interval(code)
            bins.append((lo*s,hi*s+2*e,count//64))
        assert sum(b[2] for b in bins)==M
        assert all(x[0]<y[0] for x,y in zip(bins,bins[1:]))
        if reverse:
            n,mass,small,large,root=bw[d-1]
            assert n==d and int(probe)==root
            assert bins[0][0]<=small*s<=bins[0][1]
            assert bins[-1][0]<=large*s<=bins[-1][1]
            assert sum(lo*cnt for lo,_,cnt in bins)*64<=2*mass*s
            assert 2*mass*s<=sum((hi-2*e)*cnt for _,hi,cnt in bins)*64
            total=ORBIT*sum(A[1:d+1])*2//3
            out[d]=bins
        else:
            # Compare disjoint exact-length walks with the previous cumulative run.
            last+=int(probe)*s
            last_error+=3*e
            cg=2*ce+int(old>1)
            ce,cq,cr=9*cg+cq+s-old,27*cg+cr+s-old,27*cg+s-old
            assert last<=fw[d-1]*s+3*ce
            assert fw[d-1]*s<=last+last_error
            total=6*A[d]*2//3
            out[d]=Envelope(bins,total)
        assert sum(lo*cnt for lo,_,cnt in bins)<=total<=sum(hi*cnt for _,hi,cnt in bins)
    if not reverse:out[0]=Envelope([(0,0,M-6),(1,1,6)],6)
    return out

def lower(d,k,hit,patterns,fw,bw):
    if d==k:return 0
    terms=[(v,fw[k-j]) for j,v in patterns.items() if j<=k]
    assert sum(v*f.total for v,f in terms)>=6*hit[k]
    # For each terminal pattern separately, at most f.top(m) prefixes
    # can feed the m cheapest suffix inputs. Sum the layer-cake bounds.
    rank=prev=value=0
    for cost,_,size in bw[d-k]:
        used=sum(v*f.top(rank) for v,f in terms)
        left=6*hit[k]-used
        if left<=0:break
        value+=left*(cost-prev)
        prev=cost
        rank+=size
    return value

def compute(eight):
    fw=distributions(False)
    bw=distributions(True)
    patterns={int(i):int(c) for i,c,_ in map(str.split,lines('minimal8.txt' if eight else 'minimal.txt'))}
    assert list(patterns)==list(range(3,13 if eight else 12))
    good=[int(l.split()[1]) for l in lines('depth8.txt' if eight else 'protected.txt')[:36]]
    hit=first_bad(good)
    old=[list(map(int,l.split())) for l in lines('backward.txt')[1:]]
    base_min=next(int(x[2]) for x in map(str.split,lines('triple.txt'))
                  if x[:2]==['minimum','35'])
    floor=Fraction(base_min*16**22*M,6*N)-Fraction(sum(A)-sum(good),N)
    assert floor>Fraction('1.46883244')
    print('floor for marginal method',float(floor))
    for d in (34,35):
        e=q=r=0
        for n in range(1,d+1):
            s=16**max(0,n-13)
            old_s=16**max(0,n-14)
            g=2*e+int(old_s>1)
            e,q,r=9*g+q+s-old_s,27*g+r+s-old_s,27*g+s-old_s
        raw=old[d-1][-1]*s+3*e
        deduction=0
        for k in range(3,d+1):
            bound=lower(d,k,hit,patterns,fw,bw)
            uniform=6*hit[k]*old[d-k-1][2]*16**max(0,d-k-13) if k<d else 0
            take=max(bound,uniform)
            assert M*take <= 6*hit[k]*ORBIT*(1+2*sum(A[1:d-k+1])//3)
            deduction+=take
            print('cut',d,k,uniform,bound)
        ratio=Fraction((6*raw-deduction)*M,6*ORBIT*N)
        print('radius',d,'upper',raw,'six-start deduction',deduction)
        print('ratio',ratio,float(ratio))
        if eight:
            assert 0<ratio<Fraction({34:'0.07681102',35:'1.63732976'}[d])
        if d==34:print('conditional tail lower',float(1-ratio))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    for eight in (False,True):
        print('maximum rule length',8 if eight else 7)
        compute(eight)
