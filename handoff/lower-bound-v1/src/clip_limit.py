"""An obstruction even when the first-hit endpoints of clipped sums are known."""
from bisect import bisect_right
from fractions import Fraction as Q
from forest import A
from reentry import (Adaptive,Supports,lines,scale,unit,errors,M,N,ORBIT,params,
                     weights,bounds,read,cost_tables,load_bins,selected,check_map,
                     probes,profiles,cancellations,prefix_rows,tails)

def early(tree,dots,k):
    n=35-k
    if k<=7:
        dot=next(int(a[-1]) for l in lines('coupled.txt')
                 if (a:=l.split())[:3]==['dot','35',str(k)])
        return 6*(dot*scale(n)+tree.h[k]*(2*errors(scale)[n]+1))
    return dots[n,k]+12*tree.h[k]*errors(unit)[n]

def segments(tree,k,cap,detail):
    # Bound the mass at S >= prev+1, up to and including the next
    # histogram upper endpoint. Account for the empty suffix separately.
    n=35-k
    yield 1,cap.upper(ORBIT)
    rank=prev=0
    best=cap.mass
    if detail:
        grid,left=detail
        mu,w=params(n)
        e=2*errors(unit)[n]
    for _,hi,num in tree.rev.get(n,[]):
        assert prev<=hi
        if hi>prev:
            m=M-rank
            best=min(best,cap.upper(m))
            if detail:
                j=bisect_right(grid.x,m)-1
                # The actual size can be smaller than m. Only use the
                # signed cap where a nonnegative right secant exists.
                if j+1<len(grid.dy) and grid.dy[j+1]>=0:
                    z=max(0,(prev+1-e+unit(n)-1)//unit(n))
                    price=min(32767,z*8192//mu+374*w*8192//130000)
                    best=min(best,left[price//16]+grid.upper(m))
            assert 0<=best<=cap.mass
            yield hi,best
        prev=hi
        rank+=num
    assert n==0 or rank==M

def event_rows(tree,k,cap,detail):
    n=35-k
    mean_num=ORBIT*(1+2*sum(A[1:n+1])//3)
    blocks=list(segments(tree,k,cap,detail))
    first=blocks.pop(0)
    # A decreasing step function is a sum of rectangles anchored at 0.
    for (h,v),(_,v1) in zip(blocks,blocks[1:]+[(0,0)]):
        assert v>=v1
        if v>v1:yield h*M,mean_num,v-v1
    yield first[0]*M,mean_num,first[1]

def solve(events,fixed,raw):
    # Use M times the six-start counts. Each rectangle contributes
    # v*min(u,c*b). The active slope drops at the rational breakpoint u/b.
    target=6*raw*M-6*ORBIT*N
    total=fixed*M
    slope=sum(b*v for u,b,v in events)
    for c in (4,6,8,12,14,16):
        z=total+sum(v*min(u,c*b) for u,b,v in events)
        value=Q(6*raw*M-z,6*ORBIT*N)
        print('cap',c,'floor',value,float(value))
    for u,b,v in sorted(events,key=lambda x:Q(x[0],x[1])):
        if total*b+slope*u>=target*b:
            root=Q(target-total,slope)
            assert fixed*M+sum(v*min(u,root*b) for u,b,v in events)==target
            print('threshold',root,float(root))
            return root
        total+=u*v
        slope-=b*v
    raise AssertionError('missing crossing')

def compute():
    tree=Adaptive()
    rets,moments=read(tree,bounds(tree,weights()))
    short,dots=cost_tables(tree,moments)
    masses,hist=load_bins()
    chosen=selected()
    sums=check_map(tree,chosen)
    walk=probes(tree)
    profiles(chosen,walk)  # The additional positive mass is nonnegative pointwise.
    matches=cancellations(tree)
    current={int(t[2]):int(t[6]) for s in lines('reentry.txt')
             if (t:=s.split())[:2]==['cut','35']}
    fixed=0
    raw=int(lines('backward.txt')[35].split()[-1])*scale(35)
    ordinary=[];enhanced=[];mid=[];late=0
    for k in range(3,10):
        v=early(tree,dots,k)
        print('uncapped upper',k,v)
        fixed+=v
    for k in range(10,36):
        cap=Supports(tree,k)
        rows=list(event_rows(tree,k,cap,None))
        ordinary.extend(rows)
        if k<=26:
            n=35-k
            fresh,grid=prefix_rows(tree,k,chosen,sums,None,walk,matches)
            c,_,counts=fresh
            positive=tails(hist[0,k,n])
            assert positive[0]==6*masses[0,k][0]<=counts[0]
            extra=counts[0]-positive[0]
            small={j:tails(short[n,j]) for j in c}
            left=[sum(x*small[j][p] for j,x in c.items())+positive[p]+extra
                  for p in range(2049)]
            rows=list(event_rows(tree,k,cap,(grid,left)))
            mid.extend(rows)
            prior=current[k]
        else:
            minimum=6*tree.h[k]*int(lines('backward.txt')[35-k].split()[2])*scale(35-k) if k<35 else 0
            prior=max(minimum,tree.deduction(35,k))
            late+=prior
        ceiling=sum(v*min(u,4*b) for u,b,v in rows)
        assert ceiling>=prior*M
        print('cut',k,'current',prior,'cap4 numerator',ceiling)
        enhanced.extend(rows)
    print('rank only')
    a=solve(ordinary,fixed,raw)
    print('with transport')
    b=solve(enhanced,fixed,raw)
    assert Q('6.26972970')<a<=b and b>Q('14.07204343')
    print('keep cuts 27 through 35 fixed')
    c=solve(mid,fixed+late,raw)
    assert c>=b and c>Q('21.06095371')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    compute()
