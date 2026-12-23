"""Recover paths returning to the four-step ball using paired price histograms."""
from bisect import bisect_right
from fractions import Fraction as Q
from hashlib import sha256
import lzma
from nearby import model,residual
from transport import (Adaptive,Supports,Signed,lines,M,N,ORBIT,ROOT,scale,errors,
                       unit,weights,bounds,tables,params,read,coefficients,
                       refine,cost_tables,load_bins,selected,check_map,prefix_rows,tails)

def raw():
    data=lzma.decompress((ROOT/'data/excursions.txt.xz').read_bytes())
    assert sha256(data).hexdigest()=='9ae4a0a1976c45a58a1da5df02f50531d16244fbee14a6b586377fa6de49937b'
    return data

def probes(tree):
    g,v,_=model()
    w=[v[0]]
    fw=lines('forward-hist.txt')
    err=errors(scale)
    for d,line in enumerate(raw().splitlines(),1):
        z,p,*a=map(int,line.split())
        assert z==d and len(a)==len(g)==793 and min(a)>=0
        s=scale(d)
        h=int(fw[d-1].split()[1])
        assert p<=h and h*s<=(1+Q(1,2**26))**d*(p*s+3*err[d])
        values=[x*s for x in a]
        if d<=6:assert all(x>=y for x,y in zip(values,v[d]))
        w.append(list(map(max,values,v[d])))
        u=m=0
        for x,size in sorted(((x,6*len(group)) for x,group in zip(w[d],g)),reverse=True):
            u+=size;m+=x*size
            assert m<=tree.fw[d].top(u)
    assert len(w)==24 and w[:5]==v[:5]
    return w

def profiles(chosen,w):
    groups,v,rets=model()
    base,extra={},{}
    for k in range(10,27):
        c=coefficients(rets,k,9)
        for i,keys in chosen.items():
            a=residual(k,i,c,v)
            b=residual(k,i,c,w)
            assert all(x<=y for x,y in zip(a,b))
            for h in keys:
                base[k,i,h]=a[h]
                extra[k,i,h]=b[h]-a[h]
    return base,extra

def curve(items,points,L,D):
    """Minimize (D*extra-L*b).y by fractional knapsack at a.y=P."""
    rows=[]
    constant=0
    for a,b,extra,m in items:
        r=D*extra-L*b
        if a:rows.append((r,a,m))
        else:constant+=m*min(0,r)
    # Float keys only propose an order. Verify it by exact cross-products.
    rows.sort(key=lambda x:x[0]/x[1])
    if any(r*v>s*u for (r,u,_),(s,v,_) in zip(rows,rows[1:])):
        rows.sort(key=lambda x:Q(x[0],x[1]))
    X=[0];C=[constant]
    for r,a,m in rows:
        X.append(X[-1]+a*m);C.append(C[-1]+r*m)
    for p,b in points:
        assert 0<=p<=X[-1]
        j=bisect_right(X,p)-1
        z=C[j]+L*b
        if p==X[j]:yield -((-z)//D)
        else:
            r,a,_=rows[j]
            yield -((-(z*a+(p-X[j])*r))//(D*a))

def prices_for(items,P,B,negative):
    # For the negative term price the complement and subtract from its total.
    A=sum(a*m for a,b,x,m in items)
    T=sum(b*m for a,b,x,m in items)
    E=sum(x*m for a,b,x,m in items)
    assert (A,T)==(P[0],B[0])
    points=[(A-p,T-b) if negative else (p,b) for p,b in zip(P,B)]
    solo=list(curve(items,points,0,1))
    both=solo[:]
    if T and E:
        for t in (-16,-8,-4,-2,-1,1,2,4,8,16,32):
            both=list(map(max,both,curve(items,points,t*E,T)))
    assert all(0<=x<=y<=E for x,y in zip(solo,both))
    return [[p+(E-v if negative else v) for p,v in zip(P,col)] for col in (solo,both)]

def paired(tree,chosen,prof,k,n,hist):
    groups,_,_=model()
    base,extra=prof
    other=69-2*n-k
    use=10<=other<=26
    out=[]
    for s,counts in enumerate((tree.c,tree.dead)):
        items=[(base[k,i,h],base[other,i,h] if use else 0,extra[k,i,h],
                6*len(groups[h])*counts[i])
               for i,keys in chosen.items() if counts[i] for h in keys]
        P=tails(hist[s,k,n])
        B=tails(hist[s,other,n]) if use else [0]*len(P)
        out.append([P]+prices_for(items,P,B,s))
    return list(zip(*out))

def cancellations(tree):
    rows=[list(map(int,s.split())) for s in lines('matched.txt')]
    assert [r[0] for r in rows]==list(range(5,10))
    classes={int(s.split()[0]):int(s.split()[2]) for s in lines('near-classes.txt')}
    out={}
    for i,a,b,u,m in rows:
        assert a==tree.c[i] and b==tree.dead[i] and 0<m<=min(a,b)
        assert 0<u<=a and (i==9 or u==classes[i])
        out[i]=m
    return out

def estimate(n,cap,choices,known,extended,matched,short,full,prices,tight):
    small={j:tails(short[n,j]) for j in range(3,10)}
    def shared(c):
        return [sum(x*small[j][p] for j,x in c.items()) for p in range(2049)]
    baseline=[(grid,shared(c)) for c,grid in choices]
    c,grid,counts=known
    c1,wide,sizes=extended
    a=shared(c)
    assert c==c1
    for (plus,minus),g,nums in zip(prices,(grid,wide,wide),(counts,sizes,sizes)):
        assert [plus[0],minus[0]]==nums and a[0]+plus[0]-minus[0]+g.mass==cap.mass
    assert matched.mass==wide.mass
    grids=(grid,wide,wide,matched)
    prices=prices+[prices[-1]]
    rank=prev=0
    layers=[]
    for price,num in full[n]:
        ceiling=(price+15)//16
        floor=price//16
        used=cap.mass-cap.upper(rank)
        for b,left in baseline:
            used=max(used,b.mass-b.upper(rank)+left[ceiling])
        lower=floor if prev//16<floor or price==0 else ceiling
        values=[]
        for (plus,minus),g in zip(prices,grids):
            used=max(used,a[lower]+plus[lower]-minus[floor]+g.mass-g.upper(rank))
            assert 0<=used<=cap.mass
            values.append(used)
        layers.append((price-prev,values))
        rank+=num;prev=price
    assert rank==M
    best=[0]*len(grids);total=[0]*len(grids)
    for width,values in reversed(layers):
        for j,value in enumerate(values):
            best[j]=max(best[j],value)
            total[j]+=width*best[j]
    mu,w=params(n)
    return [-((-mu*unit(n)*(130000*x-8192*w*tight))//(8192*130000)) for x in total]

def compute():
    tree=Adaptive()
    w=weights()
    ranges=bounds(tree,w)
    rets,moments=read(tree,ranges)
    tight=refine(tree,sorted(w),ranges,moments[9])
    short,_=cost_tables(tree,moments)
    full=tables(w)
    masses,hist=load_bins()
    chosen=selected()
    sums=check_map(tree,chosen)
    walk=probes(tree)
    prof=profiles(chosen,walk)
    old=[row.split() for row in lines('transport.txt')]
    cuts={(int(t[1]),int(t[2])):int(t[6]) for t in old if t[0]=='cut'}
    deductions={int(t[1]):int(t[3]) for t in old if t[0]=='radius'}
    gains={34:0,35:0}
    dual={34:0,35:0}
    matched_gain={34:0,35:0}
    matches=cancellations(tree)
    for k in range(10,27):
        known=prefix_rows(tree,k,chosen,sums,masses)
        fresh,matched=prefix_rows(tree,k,chosen,sums,None,walk,matches)
        cap=Supports(tree,k)
        choices=[]
        for l in (9,8):
            c=coefficients(rets,k,l)
            choices.append((c,Signed(tree,k,c)))
        print('added',k,*(b-a for a,b in zip(known[2],fresh[2])),cap.mass-fresh[1].mass,cap.mass)
        for d in (34,35):
            n=d-k
            if n<9:continue
            prices=paired(tree,chosen,prof,k,n,hist)
            check,solo,pair,new=estimate(n,cap,choices,known,fresh,matched,short,full,prices,tight[k])
            assert check==cuts[d,k] and new>=pair>=solo>=check and new>check
            print('cut',d,k,'old',check,'new',new,'gain',new-check,'paired',pair-solo,'matched',new-pair)
            gains[d]+=new-check
            dual[d]+=pair-solo
            matched_gain[d]+=new-pair
    for d in (34,35):
        upper=int(lines('backward.txt')[d].split()[-1])*scale(d)+3*errors(scale)[d]
        deduction=deductions[d]+gains[d]
        ratio=Q((6*upper-deduction)*M,6*ORBIT*N)
        assert 0<ratio<Q({34:'0.075742677',35:'1.61492049'}[d])
        assert 0<dual[d]<gains[d]-matched_gain[d]
        if d==35:assert 841*gains[d]<1000*matched_gain[d]<842*gains[d]
        print('radius',d,'deduction',deduction,'gain',gains[d],'paired',dual[d],'matched',matched_gain[d])
        print('ratio',ratio,float(ratio))
        if d==34:print('conditional tail',float(1-ratio))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    compute()
