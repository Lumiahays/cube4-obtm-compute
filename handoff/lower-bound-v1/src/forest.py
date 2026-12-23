"""Count first violations using the signed boundary of the suffix forest."""
from fractions import Fraction
from coupled import scale
from rearrange import A,M,N,ORBIT,distributions,lines,first_bad,lower

P=(0,18,54,54)

class Forest:
    def __init__(self):
        self.h=first_bad([int(row.split()[1]) for row in lines('depth8.txt')])
        self.c=[0]*36
        for row in lines('minimal8.txt'):
            i,count,_=map(int,row.split())
            self.c[i]=count
        self.dead=[0]*36
        for i in range(3,36):
            self.dead[i]=self.c[i]+sum(P[j]*self.h[i-j] for j in (1,2,3))-self.h[i]
            assert self.dead[i]>=0
        self.fw,self.rev=distributions(False),distributions(True)
        self.boundaries={}
        for k in range(3,36):
            self.boundaries[k]=[self.boundary(k,r) for r in range(3,k+1)]

    def boundary(self,k,r):
        # Roots above r, live nodes precisely at r, and all edges
        # that jump strictly over r. Stop a branch on its first failure.
        positive={r:self.h[r]}
        for i in range(r+1,min(k,max(12,r+2))+1):
            positive[i]=self.c[i]+sum(P[j]*self.h[i-j] for j in (1,2,3) if i-j<r)
        def mass(i):
            return self.fw[k-i].total
        assert sum(x*mass(i) for i,x in positive.items())-sum(
            self.dead[i]*mass(i) for i in range(r+1,k+1))==6*self.h[k]
        return [(i,x) for i,x in positive.items() if x]

    def cap(self,k,m):
        # Upper bound for prefixes with endpoints in any m slots per last axis.
        top={i:self.fw[k-i].top(m) for i in range(3,k+1)}
        best=6*self.h[k]
        debt=0
        for r in range(k,2,-1):
            row=self.boundaries[k][r-3]
            value=sum(x*top[i] for i,x in row)-debt
            best=min(best,value)
            f=self.fw[k-r]
            debt+=self.dead[r]*(f.total-f.top(M-m))
        assert best>=0 and best*M>=6*self.h[k]*m
        return best

    def deduction(self,d,k):
        # Ignore the empty suffix except for the separate target indicator.
        total=6*self.h[k]
        rank=prev=0
        value=total-self.cap(k,M-ORBIT)
        for price,_,size in self.rev.get(d-k,[]):
            left=total-self.cap(k,rank)
            if not left:break
            value+=(price-prev)*left
            rank+=size
            prev=price
        assert value*M<=total*ORBIT*(1+2*sum(A[1:d-k+1])//3)
        return value

def compute():
    tree=Forest()
    patterns={i:x for i,x in enumerate(tree.c) if x}
    backward=[list(map(int,row.split())) for row in lines('backward.txt')[1:]]
    dots={}
    for row in lines('coupled.txt')[5:]:
        _,d,k,_,dot=row.split()
        dots[int(d),int(k)]=6*int(dot)*scale(int(d)-int(k))
    assert len(dots)==10
    print('dead',*tree.dead)
    e=q=r=0
    errors=[0]
    for d in range(1,36):
        g=2*e+int(scale(d-1)>1)
        delta=scale(d)-scale(d-1)
        e,q,r=q+9*g+delta,r+27*g+delta,27*g+delta
        errors.append(e)
        if d<34:continue
        raw=backward[d-1][-1]*scale(d)+3*e
        if d==35:
            for k in range(3,8):
                n=35-k
                upper=dots[35,k]+6*tree.h[k]*(2*errors[n]+1)
                avg_num=6*tree.h[k]*ORBIT*(1+2*sum(A[1:n+1])//3)
                assert upper*M<avg_num
                print('below average',k,'positive slack numerator',avg_num-upper*M)
        old_total=gain=0
        for k in range(3,d+1):
            uniform=6*tree.h[k]*backward[d-k-1][2]*scale(d-k) if d>k else 0
            rank=lower(d,k,tree.h,patterns,tree.fw,tree.rev)
            old=max(rank,uniform,dots.get((d,k),0))
            old_total+=old
            new=tree.deduction(d,k)
            assert new>=rank
            if new>old:
                print('cut',d,k,'old',old,'new',new)
                gain+=new-old
        previous=next(int(t[4]) for row in lines('dots.txt')
                      if (t:=row.split())[:2]==['radius',str(d)])
        assert previous==old_total and gain>0
        ratio=Fraction((6*raw-old_total-gain)*M,6*ORBIT*N)
        print('radius',d,'deduction',old_total+gain,'gain',gain)
        print('ratio',ratio,float(ratio))
        assert 0<ratio<Fraction({34:'0.076669842',35:'1.63432134'}[d])
        if d==34:print('conditional tail',float(1-ratio))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    compute()
