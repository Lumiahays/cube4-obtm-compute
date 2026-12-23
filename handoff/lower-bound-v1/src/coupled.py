"""Use actual prefix endpoints at small cuts and the rank bound thereafter."""
from fractions import Fraction
from rearrange import A,M,N,ORBIT,lines,distributions,first_bad,lower

def scale(d):
    return 16**max(0,d-13)

def ceiling(k,hits,patterns,fw,rev):
    # Most favourable arrangement for reaching O with a bad word.
    size=6*hits[k]
    terms=[(c,fw[k-j]) for j,c in patterns.items() if j<=k]
    def cap(m):
        return min(size,sum(c*f.top(m) for c,f in terms))
    total=cap(ORBIT)  # an empty completion must already be in O
    used=m=0
    for _,hi,count in reversed(rev[35-k]):
        m+=count
        value=cap(m)
        assert value>=used
        total+=(value-used)*hi
        used=value
    assert used==size
    return total

def check():
    hits=first_bad([int(l.split()[1]) for l in lines('depth8.txt')])
    bw=[list(map(int,row.split())) for row in lines('backward.txt')[1:]]
    fw,rev=distributions(False),distributions(True)
    patterns={int(i):int(c) for i,c,_ in map(str.split,lines('minimal8.txt'))}
    rows=lines('coupled.txt')
    assert len(rows)==15
    for k in range(3,8):
        name,i,n,size=rows[k-3].split()
        assert name=='endpoints' and int(i)==k
        assert int(n)==hits[k] and 0<int(size)<=int(n)
        print('prefixes',k,hits[k],'slots',size)
    dots={}
    for row in rows[5:]:
        name,*values=row.split()
        d,k,probe,dot=map(int,values)
        assert name=='dot' and d in (34,35) and 3<=k<=7
        n,mass,low,high,root=bw[d-k-1]
        assert n==d-k and probe==root
        assert hits[k]*low<=dot<=hits[k]*high
        # Every 3-letter first hit leaves the initial partition intact.
        if k==3:assert 3*dot==2*hits[k]*root
        dots[d,k]=6*dot*scale(n)
    assert len(dots)==10
    e=q=r=0
    errors=[0]
    for d in range(1,36):
        g=2*e+int(scale(d-1)>1)
        delta=scale(d)-scale(d-1)
        e,q,r=q+9*g+delta,r+27*g+delta,27*g+delta
        errors.append(e)
        if d<34:continue
        raw=bw[d-1][-1]*scale(d)+3*e
        deduction=improvement=0
        taken={}
        for k in range(3,d):
            rank=lower(d,k,hits,patterns,fw,rev)
            minimum=6*hits[k]*bw[d-k-1][2]*scale(d-k)
            old=max(rank,minimum)
            new=max(old,dots.get((d,k),0))
            if k<=7:print('cut',d,k,'previous',old,'direct',dots[d,k])
            taken[k]=new
            deduction+=new
            improvement+=new-old
        ratio=Fraction((6*raw-deduction)*M,6*ORBIT*N)
        assert improvement>0 and 0<ratio
        print('radius',d,'six-start deduction',deduction,'increase',improvement)
        print('ratio',ratio,float(ratio))
        assert ratio<Fraction({34:'0.076698095',35:'1.63513555'}[d])
        if d==34:print('conditional tail lower',float(1-ratio))
    # Maximum possible gain from completely resolving cuts through K.
    budget=0
    for k in range(3,16):
        cap=ceiling(k,hits,patterns,fw,rev)
        if k<=7:
            cap=min(cap,dots[35,k]+6*hits[k]*(2*errors[35-k]+1))
        assert cap>=taken[k]
        budget+=cap
        if k>=12:
            base=Fraction((6*bw[-1][-1]*scale(35)-budget)*M,6*ORBIT*N)
            later=sum(hits[j]*(1+2*sum(A[1:36-j])//3) for j in range(k+1,36))
            avg=base-Fraction(later,N)
            fixed=base-Fraction(sum(taken[j] for j in taken if j>k)*M,6*ORBIT*N)
            if k==13:assert avg>Fraction('1.12978446')
            if k==14:assert fixed>Fraction('1.11924777')
            print('through',k,'average ceiling floor',float(avg),'unchanged later floor',float(fixed))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    check()
