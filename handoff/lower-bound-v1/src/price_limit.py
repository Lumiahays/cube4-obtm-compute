"""Feasible distributions for the relaxation retaining one mean and all rank bounds."""
from fractions import Fraction as Q
from itertools import combinations
from collections import Counter
from tilted import Adaptive,Supports,WEIGHT,A,M,ORBIT,N,lines,scale,unit,errors,tables,moments
from relaxation import top_lower

def floor_polygon(tree,k,x):
    # At the sampled ranks, lower bounds on the minimum normalised
    # true top sums. Their upper concave hull is still a lower bound.
    den=M*(1<<80)
    vertices=[]
    for m in x:
        y=den
        for t in range(k-2):
            f=tree.fw[t]
            y=min(y,int((den*top_lower(f,m))//f.total))
        while len(vertices)>1:
            (p,a),(q,b)=vertices[-2:]
            if (b-a)*(m-q)>(y-b)*(q-p):break
            vertices.pop()
        vertices.append((m,y))
    return list(zip(*vertices))

class Polygon:
    def __init__(self,x,y):
        self.x,self.y=x,y
        self.dx=[b-a for a,b in zip(x,x[1:])]
        self.dy=[b-a for a,b in zip(y,y[1:])]
        assert x[0]==y[0]==0 and x[-1]==M and y[-1]>0
        assert min(self.dx)>0 and min(self.dy)>=0
        assert all(a*d>=b*c for a,b,c,d in zip(self.dy,self.dx,self.dy[1:],self.dx[1:]))
    def witness(self,order,n):
        # Equalise the assigned mass inside each bin. A separate allowance
        # for O accounts for the empty completion, which lies at feature 12.
        j=m=0
        dg=[0]*len(self.dy)
        ds=[0]*len(self.dy)
        max12=Q(0)
        for price,g,num in order:
            hi=price+(1<<max(0,price.bit_length()-9))-1
            count=num
            subtotal=Q(0)
            while count:
                length=min(count,self.x[j+1]-m)
                dg[j]+=length*g
                ds[j]+=length*hi
                if g==12:subtotal+=Q(length*self.dy[j],self.dx[j])
                count-=length
                m+=length
                if m==self.x[j+1]:j+=1
            if g==12:max12=max(max12,subtotal/num)
        assert m==M and j==len(dg)
        def mean(row):
            return sum(Q(v*y,x) for v,y,x in zip(row,self.dy,self.dx))/self.y[-1]
        return mean(dg),mean(ds)*unit(n)+2*errors(unit)[n]+ORBIT*max12/self.y[-1]

def nearest(points,target):
    # Linear interpolation between two distributions on opposite sides.
    values=[s for g,s in points if g==target]
    for (a,u),(b,v) in combinations(sorted(points),2):
        if a<target<b:values.append(((b-target)*u+(target-a)*v)/(b-a))
    return min(values) if values else None

def orders(cells,n):
    # The orders are arbitrary witnesses, not correctness assumptions.
    yield sorted(cells,key=lambda t:(t[1]==12,t[1],t[0]))
    yield sorted(cells,key=lambda t:(-t[1],t[0]))
    yield sorted(cells,key=lambda t:(t[1]==12,t[0],t[1]))
    if n<8:
        yield sorted(cells,key=lambda t:(t[1]==12,t[0],-t[1]))
    else:
        rate=(2*ORBIT*sum(A[1:n+1])//3)
        w=WEIGHT[35][n-9] if n>=9 else 0
        for weight in sorted({0,w,max(0,w-4),w+4,max(0,w-22),w+22,w+50}):
            yield sorted(cells,key=lambda t:t[0]*10000*M*unit(n)+t[1]*rate*weight)

def compute():
    tree=Adaptive()
    bounds=moments(tree)
    hist=tables()
    groups=Counter()
    for price,g,c in hist[1]:groups[g]+=c
    hist[0]=[(0,g,c) for g,c in groups.items()]
    ceilings=[0,0,0,0]
    old=errors(scale)
    for row in lines('coupled.txt')[5:]:
        _,d,k,probe,dot=row.split()
        if int(d)!=35:continue
        n=35-int(k)
        a=6*(int(dot)*scale(n)+tree.h[int(k)]*(2*old[n]+1))
        for i in range(len(ceilings)):ceilings[i]+=a
    for k in range(8,36):
        n=35-k
        cap=Supports(tree,k,120)
        curves=[Polygon(cap.x,cap.y),Polygon(*floor_polygon(tree,k,cap.x))]
        points=[[],[]]
        for order in orders(hist[n],n):
            for curve,pts in zip(curves,points):
                pts.append(curve.witness(order,n))
        l,h=[Q(z,cap.mass) for z in bounds[k]]
        for i,pts in enumerate(points):
            a,b=nearest(pts,l),nearest(pts,h)
            assert a is not None and (b is not None or (i==1 and k>=34))
            best=max(a,b) if b is not None else a
            num=best*cap.mass
            take=-(-num.numerator//num.denominator)
            ceilings[i]+=take
            # The current interval permits any feasible value between the
            # endpoints. Compare it to the worst case with an exact mean.
            relaxed=min([a]+([b] if b is not None else [])+
                        [s for g,s in pts if l<=g<=h])
            z=relaxed*cap.mass
            take2=-(-z.numerator//z.denominator)
            ceilings[i+2]+=take2
            assert 0<=take2<=take
            print('cut',k,'method',i,'ceiling',take,'both',int(b is not None),'interval',take2)
    raw=6*int(lines('backward.txt')[-1].split()[-1])*scale(35)
    for i,total in enumerate(ceilings):
        ratio=Q((raw-total)*M,6*ORBIT*N)
        assert ratio>Q(('1.61618253','1.56221115','1.62092501','1.56384672')[i])
        print('method',i,'max deduction',total,'floor',ratio,float(ratio))
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    compute()
