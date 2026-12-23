"""Transport known residual inputs before applying the rank upper bound."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import lzma
from nearby import model,select,residual
from pair_moments import pairs
from returns import (Adaptive,Supports,Residual,Signed,lines,M,N,ORBIT,ROOT,scale,
                     errors,unit,weights,bounds,tables,params,weighted_bytes,read,
                     coefficients,coefficient_table,refine,cost_tables)

def price_bytes():
    raw=b''.join(lzma.decompress((ROOT/f'data/near-prices-{i}.txt.xz').read_bytes()) for i in range(4))
    assert sha256(raw).hexdigest()=='8eeb27612b7bfbacb0e8674a4e638d3120d3220c7a3558b944a8c6413d3b47cb'
    return raw

def load_bins():
    rows=iter(price_bytes().decode().splitlines())
    mass={}
    for sign in (0,1):
        for k in range(10,27):
            label,s,t,total,score=next(rows).split()
            assert (label,int(s),int(t))==('mass',sign,k)
            mass[sign,k]=int(total),int(score)
    probes=weighted_bytes().decode().splitlines()
    prices={}
    for n in range(9,26):
        assert next(rows).split()==['depth',str(n),probes[n-8].split()[1]]
        for sign in (0,1):
            for k in (34-n,35-n):
                if k<10:continue
                kind,s,t,*cells=next(rows).split()
                assert (kind,int(s),int(t))==('bins',sign,k)
                v=[tuple(map(int,a.split(':'))) for a in cells]
                assert all(0<=x<32768 and x%16==0 and m>0 for x,m in v)
                assert all(a[0]<b[0] for a,b in zip(v,v[1:]))
                assert sum(m for x,m in v)==mass[sign,k][0]
                prices[sign,k,n]=v
    assert next(rows,None) is None
    return mass,prices

def selected():
    chosen={i:[] for i in range(3,9)}
    for i,h,g in select():chosen[i].append(h)
    return chosen

def check_map(tree,chosen):
    # Independently recover the sum of output scores using the earlier
    # pair pullback matrices, without computing the output endpoints.
    groups,_,_=model()
    rows=coefficient_table('directional-pairs.txt','boundary-pairs.txt')
    sums={}
    masks=[(1<<a)|(1<<b) for a,b in pairs]
    active={}
    for i,keys in chosen.items():
        for h in keys:
            if h in active:continue
            frequency=Counter()
            for state in groups[h]:
                for j,p in enumerate(masks):
                    if any(p&c==p for c in state):frequency[j]+=1
            assert sum(frequency.values())==84*len(groups[h])
            active[h]=frequency
    classes={int(i):(int(n),int(a)) for i,n,a in
             (row.split() for row in lines('near-classes.txt'))}
    assert set(classes)==set(range(3,9))|set(range(-8,-4))
    for s in lines('near-map.txt'):
        i,c,num,distinct=map(int,s.split())
        assert 0<distinct<=num and c==(tree.c[i] if i>0 else tree.dead[-i])
        assert num==c*sum(len(groups[h]) for h in chosen[abs(i)])
        assert c==rows[i][0]==classes[i][0] and 0<classes[i][1]<=c
        for h in chosen[abs(i)]:
            sums[i,h]=sum(rows[i][1][j]*f for j,f in active[h].items())
    return sums

def prefix_rows(tree,k,chosen,sums,masses,walk=None,matches=None):
    groups,v,rets=model()
    c=coefficients(rets,k,9)
    if walk is not None:v=walk
    original=Residual(tree,k,c)
    counts=[0,0]
    scores=[0,0]
    rows=[]
    for i,keys in chosen.items():
        r=residual(k,i,c,v)
        cells=sorted(((r[h],6*len(groups[h])) for h in keys if r[h]),reverse=True)
        amount=sum(x*y for x,y in cells)
        for sign,num in enumerate((tree.c[i],tree.dead[i])):
            if not num:continue
            counts[sign]+=amount*num
            scores[sign]+=6*sum(sums[(-i if sign else i),h]*r[h] for h in keys)
        rows.append((i,cells,amount))
    if masses is not None:
        assert all((counts[s],scores[s])==tuple(6*x for x in masses[s,k]) for s in (0,1))
    row=Residual(tree,k,c)
    assert all(1176*x<2**128 for x in counts)
    # Each point of B has exactly its known residual mass. For several
    # prefix sizes combine its leading entries with the old rank shifts.
    for i,cells,amount in rows:
        f,a,b,old,total=original.parts[i-3]
        shifts=dict(old)
        u=z=0
        for x,num in cells:
            prev=u
            u+=num;z+=x*num
            if u.bit_length()==prev.bit_length() and z!=amount:continue
            for m,v0 in old.items():
                shifts[u+m]=max(shifts.get(u+m,0),z+v0)
        # The returned component and selected atoms overlap in space.
        # Discount both using a single union of their largest inputs.
        selected_set=set(chosen[i])
        r=residual(k,i,c,v)
        known=sorted(((x if h in selected_set else x-r[h],6*len(groups[h]))
                      for h,x in enumerate(v[k-i])),reverse=True)
        zz=uu=0
        for x,m in known:
            if not x:break
            prev=uu
            uu+=m;zz+=m*x
            if uu.bit_length()!=prev.bit_length() or uu//5000!=prev//5000:
                shifts[uu]=max(shifts.get(uu,0),zz)
        shifts[uu]=max(shifts.get(uu,0),zz)
        assert zz<=f.total-total+amount
        if i>=5:assert zz==f.total-total+amount
        assert all(0<=m<=M and z<=f.top(m) for m,z in shifts.items())
        assert amount<=total
        row.parts[i-3]=f,a,b,shifts,total-amount
    row.h[k]-=(counts[0]-counts[1])//6
    assert 6*row.h[k]==sum((a-b)*v for _,a,b,_,v in row.parts)
    result=c,Signed(tree,k,c,row=row),counts
    if matches is None:return result
    # Paired factors have the same action on the unknown input after
    # averaging over the stabilizers of the two boundary axes.
    for i,num in matches.items():
        f,a,b,shifts,total=row.parts[i-3]
        assert 0<=num<=min(a,b)
        row.parts[i-3]=f,a-num,b-num,shifts,total
    return result,Signed(tree,k,c,row=row)

def tails(entries):
    out=[0]*2049
    for price,m in entries:out[price//16]+=6*m
    for i in range(2047,-1,-1):out[i]+=out[i+1]
    return out

def estimate(tree,k,n,cap,old,known,short,full,prices,tight):
    small={j:tails(short[n,j]) for j in range(3,10)}
    def shared(c):
        return [sum(x*small[j][p] for j,x in c.items()) for p in range(2049)]
    baseline=[(grid,shared(c)) for c,grid in old]
    c,grid,counts=known
    a=shared(c)
    plus,minus=[tails(prices[s,k,n]) for s in (0,1)]
    assert [plus[0],minus[0]]==counts and a[0]+plus[0]-minus[0]+grid.mass==cap.mass
    rank=prev=old_sum=0
    layers=[]
    for price,num in full[n]:
        ceiling=(price+15)//16
        floor=price//16
        used=cap.mass-cap.upper(rank)
        for b,left in baseline:
            used=max(used,b.mass-b.upper(rank)+left[ceiling])
        # If this price opens a new coarse bin, the entire bin remains.
        lower=floor if prev//16<floor or price==0 else ceiling
        fresh=a[lower]+plus[lower]-minus[floor]+grid.mass-grid.upper(rank)
        assert 0<=used<=cap.mass and fresh<=cap.mass
        old_sum+=used*(price-prev)
        layers.append((price-prev,max(used,fresh)))
        rank+=num;prev=price
    assert rank==M
    # Actual tail masses are nonincreasing in the price threshold.
    best=new_sum=0
    for width,value in reversed(layers):
        best=max(best,value)
        new_sum+=width*best
    mu,w=params(n)
    def result(value):
        return -((-mu*unit(n)*(130000*value-8192*w*tight))//(8192*130000))
    return result(old_sum),result(new_sum)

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
    old=[row.split() for row in lines('return-bounds.txt')]
    cuts={(int(t[1]),int(t[2])):int(t[6]) for t in old if t[0]=='cut'}
    deductions={int(t[1]):int(t[3]) for t in old if t[0]=='radius'}
    gains={34:0,35:0}
    ceiling={(int(a[1]),int(a[3])):int(a[5]) for line in lines('price-limit.txt')
             if (a:=line.split())[0]=='cut'}
    reached={k:v for (d,k),v in cuts.items() if d==35}
    floor=next(Q(a[6]) for s in lines('price-limit.txt') if (a:=s.split())[:2]==['method','0'])
    for k in range(10,27):
        known=prefix_rows(tree,k,chosen,sums,masses)
        cap=Supports(tree,k)
        choices=[]
        for l in (9,8):
            c=coefficients(rets,k,l)
            choices.append((c,Signed(tree,k,c)))
        print('known',k,cap.mass-choices[0][1].mass,*known[2],cap.mass-known[1].mass,cap.mass)
        for d in (34,35):
            n=d-k
            if n<9:continue
            check,new=estimate(tree,k,n,cap,choices,known,short,full,hist,tight[k])
            assert check==cuts[d,k] and new>check
            if d==35:reached[k]=new
            print('cut',d,k,'old',check,'new',new,'gain',new-check)
            gains[d]+=new-check
    for method in (0,1):
        crossed=[k for k in reached if reached[k]>ceiling[k,method]]
        assert crossed==list(range(8,(21,14)[method]))
        print('above single mean ceiling',method,*crossed)
    for d in (34,35):
        raw=int(lines('backward.txt')[d].split()[-1])*scale(d)+3*errors(scale)[d]
        deduction=deductions[d]+gains[d]
        ratio=Q((6*raw-deduction)*M,6*ORBIT*N)
        assert 0<ratio<Q({34:'0.075765249',35:'1.61538525'}[d])
        if d==35:assert floor>Q('1.61618253') and floor-ratio>Q('0.00079728')
        print('radius',d,'deduction',deduction,'gain',gains[d])
        print('ratio',ratio,float(ratio))
        if d==34:print('conditional tail',float(1-ratio))
        else:print('old floor minus new ratio',floor-ratio,float(floor-ratio))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    compute()
