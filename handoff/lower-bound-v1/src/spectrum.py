"""Exact small permutation kernels and numerical singular spectra, no external packages."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations,permutations,product
from math import sqrt
from verify import slots,action,baseline,N

A=baseline(35)
WIDTH=20
assert sum(A)<1<<(8*WIDTH)
def pieces(kind):
    # A corner position and one of its three normals give 21 oriented slots.
    # Wing orientation is fixed once its destination is known.
    return [(p,a if kind=='K' else 0) for p,a in slots()
            if sum(abs(v)==3 for v in p)=={'C':1,'W':2,'K':3}[kind]
            and (kind=='K' or a==next(i for i,x in enumerate(p) if abs(x)==3))
            and p!=(-3,-3,-3)]

def geometry(mode):
    ordered=mode=='WWo'
    mode=mode.rstrip('o')
    kinds=[pieces(k) for k in mode]
    same=len(mode)==2 and mode[0]==mode[1]
    if ordered:
        points=list(permutations(range(24),2))
    elif same:
        points=[(i,j) for i,j in combinations(range(len(kinds[0])),2)
                if kinds[0][i][0]!=kinds[0][j][0]]
    else:points=list(product(*(range(len(s)) for s in kinds)))
    num={p:i for i,p in enumerate(points)}
    def name(k,x,i):
        if k!='C':return i
        p=x[i][0]
        return next(2*a+(v>0) for a,v in enumerate(p) if abs(v)==3)
    def canonical(p):return tuple(sorted(p)) if same and not ordered else tuple(p)
    types=[canonical(name(k,x,i) for k,x,i in zip(mode,kinds,p)) for p in points]
    perms=[]
    for j in range(27):
        moves=[]
        for k,x in zip(mode,kinds):
            def move(t):
                p,a=action(j,t)
                return x.index((p,a if k=='K' else 0))
            moves.append(list(map(move,x)))
        perm=[num[canonical(m[i] for m,i in zip(moves,p))] for p in points]
        assert sorted(perm)==list(range(len(points)))
        perms.append(perm)
    for j,f in enumerate(perms):
        assert all(perms[3*(j//3)+2-j%3][x]==i for i,x in enumerate(f))
    return points,types,perms,tuple(map(len,kinds))

def kernel(types,perms,depths):
    # Pack the start-type columns into 160-bit integer fields, without carries.
    labels={s:j for j,s in enumerate(sorted(set(types)))}
    mult=Counter(types)
    size=[mult[s] for s in labels]
    m=len(types)
    total=[1<<(8*WIDTH*labels[t]) for t in types]
    f=[total]+[[0]*m for _ in range(8)]
    for d in range(1,max(depths)+1):
        # Allow all previous axes and strictly smaller widths on this axis.
        sums=[sum(v) for v in zip(*f)]
        nxt=[]
        for b in range(9):
            stop=(b//3+1)*3
            allow=sums if d==1 else [x-sum(t) for x,t in zip(sums,zip(*f[b:stop]))]
            x,y,z=perms[3*b:3*b+3]  # inverse angles permute the same triple
            nxt.append([allow[i]+allow[j]+allow[k] for i,j,k in zip(x,y,z)])
        f=nxt
        total=[s+sum(v) for s,v in zip(total,zip(*f))]
        if d in depths:
            a=sum(A[:d+1])
            table=[]
            for u in total:
                raw=u.to_bytes(WIDTH*len(labels),'little')
                row=[int.from_bytes(raw[i:i+WIDTH],'little') for i in range(0,len(raw),WIDTH)]
                assert sum(row)==a
                table.append(row)
            assert [sum(col) for col in zip(*table)]==[n*a for n in size]
            yield d,table,list(labels),size

def residual(mode,points,dims,col):
    # Orthogonal complement of constants and, for pairs, one-site functions.
    m=len(points)
    z=sum(col)
    v=[x*m-z for x in col]
    if len(mode)==1:return v,m
    if mode=='WWo':
        # Row and column effects on ordered off-diagonal pairs. On the
        # zero-sum subspace their Gram matrix is [[n-1,-1],[-1,n-1]].
        n=dims[0]
        r=[0]*n;c=[0]*n
        for (i,j),x in zip(points,v):r[i]+=x;c[j]+=x
        q=n*(n-2)
        return [q*x-(n-1)*(r[i]+c[j])-c[i]-r[j] for (i,j),x in zip(points,v)],m*q
    if mode[0]!=mode[1]:
        a,b=dims
        r=[0]*a;c=[0]*b
        for (i,j),x in zip(points,v):r[i]+=x;c[j]+=x
        out=[m*x-a*r[i]-b*c[j] for (i,j),x in zip(points,v)]
        return out,m*m
    n=dims[0];g=3 if mode=='KK' else 1
    degree=n-g
    r=[0]*n
    for (i,j),x in zip(points,v):r[i]+=x;r[j]+=x
    # Incidence Gram eigenvalues D (within a vertex group), D-g (between groups).
    block=[sum(r[i:i+g]) for i in range(0,n,g)]
    q=degree*(degree-g)
    adjust=[(degree-g)*x+block[i//g] for i,x in enumerate(r)]
    return [q*x-adjust[i]-adjust[j] for (i,j),x in zip(points,v)],m*q

def svd(columns,vectors):
    import ctypes as c
    import ctypes.util
    lib=c.CDLL(c.util.find_library('lapack') or 'liblapack.so')
    m=len(columns[0]);n=len(columns)
    assert m>=n
    data=(c.c_double*(m*n))(*(v for col in columns for v in col))
    vals=(c.c_double*n)()
    length=16*(m+n)
    work=(c.c_double*length)()
    info=c.c_int(0)
    def ptr(x):return c.byref(c.c_int(x))
    vt=(c.c_double*(n*n))()
    lib.dgesvd_(b'N',b'S' if vectors else b'N',ptr(m),ptr(n),data,ptr(m),vals,None,ptr(1),vt,ptr(n),
                work,ptr(length),c.byref(info))
    assert info.value==0
    return list(vals),vt[::n]

def feature(mode,labels,size,types,table,w,a):
    wings=pieces('W')
    def edge(i):
        return tuple(v if abs(v)==3 else 0 for v in wings[i][0])
    def good(t):
        i,j=t
        return i//2==j//2 if mode=='CC' else edge(i)==edge(j)
    keep=[i for i,t in enumerate(labels) if good(t)]
    m=len(types)
    r=sum(size[i] for i in keep)
    z=sum(w[i]*sqrt(size[i]) for i in keep)
    cos2=z*z/(r*(1-r/m))  # w is already orthogonal to the constant
    count=sum(row[i] for row,t in zip(table,types) if good(t) for i in keep)
    print('feature',mode,'cos2',format(cos2,'.7g'),'uniform',Q(r,m),
          'retained',Q(count,r*a),'decimal',format(count/(r*a),'.10f'))

def run(mode,depths):
    points,types,perms,dims=geometry(mode)
    for d,table,labels,size in kernel(types,perms,depths):
        a=sum(A[:d+1]);m=len(points)
        cols=[]
        mins=[]
        for j,col in enumerate(zip(*table)):
            v,q=residual(mode,points,dims,col)
            assert sum(v)==0
            if len(dims)==2:
                checks=Counter()
                for (x,y),z in zip(points,v):
                    checks[0,x]+=z
                    checks[int(mode[0]!=mode[1] or mode=='WWo'),y]+=z
                assert not any(checks.values())
            cols.append([x/(a*q*sqrt(size[j])) for x in v])
            mins.append((Q(m*min(col),size[j]),j,col.index(min(col))))
        values,w=svd(cols,d==35 and mode in ('CC','WW'))
        h,j,i=min(mins)
        print(mode,d,m,len(labels),'norm',format(values[0],'.7g'),'next',format(values[1],'.7g'),
              'density',format(float(h/a),'.10f'),'ratio',format(float(h/N),'.10g'),
              'label',labels[j],'point',points[i],flush=True)
        if d==35:
            assert h>N
            print('exact',mode,h/N)
            if mode in ('CC','WW'):
                feature(mode,labels,size,types,table,w,a)

def split_count(start,end,perms):
    # Separate 17 forward letters and up to 18 inverse letters, with
    # decreasing widths for the reverse walk. Store ordinary integers.
    m=len(perms[0])
    def layers(start,reverse=False):
        seed=[0]*m
        seed[start]=1
        prev={}
        for _ in range(18):
            total=[sum(v) for v in zip(*prev.values())] if prev else seed
            current={}
            for b in range(9):
                ok=total.copy()
                for h,vec in prev.items():
                    if h//3==b//3 and (h<=b if reverse else h>=b):
                        ok=[x-y for x,y in zip(ok,vec)]
                row=[0]*m
                for perm in perms[3*b:3*b+3]:
                    for i,t in enumerate(perm):
                        row[t]+=ok[i]
                current[b]=row
            prev=current
            yield prev
    count=int(start==end)
    for d,left in enumerate(layers(start),1):
        count+=sum(col[end] for col in left.values())
        if d==17:break
    legal=[]
    for b in range(9):
        legal.append([sum(v) for v in zip(*(col for h,col in left.items()
                                           if h//3!=b//3 or h<b))])
    for d,right in enumerate(layers(end,True),18):
        count+=sum(x*y for b,col in right.items() for x,y in zip(legal[b],col))
        if d>=34:yield d,count

def third_order(pts,T,a,idx):
    # L sums over all replacements of any one destination coordinate.
    # Each correction is a sum of two-coordinate functions. Zero final
    # pair marginals certify the projection independently of the factors.
    m=len(pts)
    groups=[(24*y+z,576+24*x+z,1152+24*x+y) for x,y,z in pts]
    def marginals(v):
        sums=[0]*1728
        for (i,j,k),x in zip(groups,v):
            sums[i]+=x
            sums[j]+=x
            sums[k]+=x
        return sums
    raw=[m*row[1]-a for row in T]
    v=raw
    scale=1
    for lam in (66,42,45,20,21,23,24):
        s=marginals(v)
        v=[lam*x-s[i]-s[j]-s[k] for (i,j,k),x in zip(groups,v)]
        scale*=lam
    assert not any(marginals(v))
    assert sum((x*scale-y)*y for x,y in zip(raw,v))==0
    # Sum over each single destination. The one-coordinate Gram matrix
    # on zero-mean functions has diagonal 23*22 and off-diagonal -22.
    single=[[0]*24 for _ in range(3)]
    for pt,x in zip(pts,raw):
        for i,j in enumerate(pt):single[i][j]+=x
    def one_term(i,j):
        return Q(21*single[i][j]+sum(row[j] for row in single),24*21*22)
    fitted=[[one_term(i,j) for j in range(24)] for i in range(3)]
    for i in range(3):
        for j in range(24):
            assert single[i][j]==528*fitted[i][j]-22*sum(row[j] for row in fitted)
    one=sum(fitted[i][j] for i,j in enumerate(pts[idx]))/a
    residual=Q(v[idx],a*scale)
    two=Q(raw[idx],a)-one-residual
    print('cycle_contributions','one',one,'two',two,'three',residual)
    print('decimal',*(format(float(t),'.10f') for t in (one,two,residual)))
    share=Q(sum(y*y for y in v),scale**2*sum(x*x for x in raw))
    if a==sum(A):
        assert share<Q(1,100000) and max(map(abs,v))*10000<32*a*scale
    print('triple_residual',format(float(residual),'.10g'),
          'max_abs',format(max(map(abs,v))/(a*scale),'.10g'),
          'energy_fraction',format(float(share),'.10g'),'exact',share)

def triple():
    moves=geometry('W')[2]
    pts=list(permutations(range(24),3))
    pos={p:i for i,p in enumerate(pts)}
    perms=[[pos[f[i],f[j],f[k]] for i,j,k in pts] for f in moves]
    src=(0,2,8)
    end=(2,8,0)
    types=[int(p==src) for p in pts]
    check=dict(split_count(pos[src],pos[end],perms))
    m=len(pts)
    for d,T,L,S in kernel(types,perms,(34,35)):
        u=T[pos[end]][1]
        assert L==[0,1] and S==[m-1,1] and u==check[d]
        wins=[p for p,row in zip(pts,T) if row[1]==u]
        assert u==min(row[1] for row in T) and wins==[end,(8,0,2)]
        print('triple',d,'from',src,'minima',wins,'count_each',u,
              'density',format(m*u/sum(A[:d+1]),'.10f'),
              'ratio',format(m*u/N,'.10f'),'exact',Q(m*u,N))
        third_order(pts,T,sum(A[:d+1]),pos[end])
        if d==34:
            assert Q(N-m*u,N)>Q(90727765,100000000)
            print('at_least_35',Q(N-m*u,N),format(1-m*u/N,'.10f'))
        else:
            assert N<m*u and 1000*m*u<1956*N

if __name__=='__main__':
    for mode in ('C','W','K','CC','WW','WWo','KK','CW','CK','WK'):
        run(mode,(12,24,35))
    triple()
