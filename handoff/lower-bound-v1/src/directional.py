"""Certify directional pair constraints on first violations."""
from fractions import Fraction as Q
from hashlib import sha256
import lzma
from direction import profiles,weights,params
from tilted import Adaptive,M,N,ORBIT,scale,lines,A,unit,errors,ROOT,spatial_bytes,Supports
from pair_moments import axial,pairs,vectors,dot,moment_ranges

def coefficient_table(name,reference):
    out={}
    counts={int(i):int(n) for i,n,*_ in (row.split() for row in lines(reference))}
    for line in lines(name):
        i,n,*row=map(int,line.split())
        assert i not in out and counts[i]==n and n>0
        assert len(row)==276 and 0<=min(row)<=max(row)<=19*n and sum(row)==1648*n
        out[i]=(n,row)
    assert set(out)==set(counts)
    return out

def extrema(v,b,w,count=1,axial_sum=None):
    # Dualize the mass pulled back onto the initial 84 monochromatic pairs.
    same=[x for x,p in zip(v,pairs) if p in axial]
    other=[x for x,p in zip(v,pairs) if p not in axial]
    lo,hi=374*b*count,1176*b*count
    floor,ceil=374*count,1176*count
    if axial_sum is not None:
        assert floor<=axial_sum<=ceil
        floor=ceil=axial_sum
    for t in {0}|{x-y for x in set(same) for y in set(other) if x>y}:
        values=sorted(other+[x-t for x in same])
        lo=max(lo,count*dot(values,reversed(w))+floor*t)
        hi=min(hi,count*dot(values,w)+ceil*t)
    assert lo<=hi
    return lo,hi

def bounds(tree,w):
    exact=coefficient_table('directional-pairs.txt','boundary-pairs.txt')
    padded=coefficient_table('directional-padded.txt','padded.txt')
    f=list(vectors())
    spans=[extrema(v,6 if t==0 else 4*A[t],sorted(w)) for t,v in enumerate(f)]
    out=moment_ranges(tree,exact,padded,spans,f,374,1176)
    direct=[tuple(map(int,row.split())) for row in lines('check-directional.txt')]
    assert [k for k,h,m in direct]==list(range(3,8))
    for k,h,m in direct:
        assert h==tree.h[k] and out[k]==(m,m)
    return out

def weighted_bytes():
    data=b''.join(lzma.decompress((ROOT/f'data/weighted-{i}.txt.xz').read_bytes()) for i in range(4))
    assert sha256(data).hexdigest()=='d6e7100a0a78c68b1878e74ac3389f0f6871fc1dfad7e6b940c454b697a9470b'
    return data

def cells(row):
    a=[tuple(map(int,s.split(':'))) for s in row]
    assert all(x[0]<y[0] for x,y in zip(a,a[1:]))
    assert min(m for j,m in a)>0 and sum(m for j,m in a)==M
    return a

def tables(w):
    rows=weighted_bytes().decode().splitlines()
    probes=spatial_bytes().decode().splitlines()
    assert len(rows)==20 and rows[0].startswith('freq ')
    freq=cells(rows[0].split()[1:])
    assert freq[0]==(374,48) and freq[-1]==(1176,6)
    total=dot(*zip(*freq))
    assert total*23==7*sum(w)*M
    err=errors(unit)
    v=list(profiles())
    hist={}
    for n,line in enumerate(rows[1:],9):
        level,probe,joint,*data=line.split()
        assert int(level)==n and probe==probes[n-1].split()[1]
        assert int(joint)*unit(n)<=dot(v[n-1],w)<=int(joint)*unit(n)+2*total*err[n]
        hist[n]=cells(data)
        assert 0<=hist[n][0][0]<=hist[n][-1][0]<32768
    return hist

def estimate(cap,cells,n,moment):
    mu,w=params(n)
    rank=prev=total=0
    for price,count in cells:
        total+=(price-prev)*(cap.mass-cap.upper(rank))
        rank+=count
        prev=price
    assert rank==M
    return -((-mu*unit(n)*(130000*total-8192*w*moment))//(8192*130000))

def compute():
    tree=Adaptive()
    weights0=weights()
    hist=tables(weights0)
    ranges=bounds(tree,weights0)
    old=[s.split() for s in lines('tilted.txt')]
    deductions={int(t[1]):int(t[3]) for t in old if t[0]=='radius'}
    cuts={(int(t[1]),int(t[2])):int(t[8]) for t in old if t[0]=='cut'}
    limits={int(t[1]):(int(t[5]),int(t[9])) for s in lines('price-limit.txt')
            if (t:=s.split())[0]=='cut' and t[3]=='0'}
    gains={34:0,35:0}
    crossed=[[],[]]
    for k in range(8,27):
        print('moment',k,*ranges[k])
        cap=Supports(tree,k)
        for d in (34,35):
            n=d-k
            if n<9:continue
            new=estimate(cap,hist[n],n,ranges[k][1])
            base=cuts[d,k]
            gain=max(0,new-base)
            assert gain>0
            gains[d]+=gain
            if d==35:
                for a,limit in zip(crossed,limits[k]):
                    if new>limit:a.append(k)
            print('cut',d,k,'old',base,'new',new,'gain',gain)
    assert crossed==[list(range(8,13)),list(range(8,26))]
    print('above exact mean ceiling',*crossed[0])
    print('above interval ceiling',*crossed[1])
    for d in (34,35):
        raw=int(lines('backward.txt')[d].split()[-1])*scale(d)+3*errors(scale)[d]
        deduction=deductions[d]+gains[d]
        ratio=Q((6*raw-deduction)*M,6*ORBIT*N)
        assert 0<ratio<Q({34:'0.07600944',35:'1.61996723'}[d])
        print('radius',d,'deduction',deduction,'gain',gains[d])
        print('ratio',ratio,float(ratio))
        if d==34:print('conditional tail',float(1-ratio))
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    compute()
