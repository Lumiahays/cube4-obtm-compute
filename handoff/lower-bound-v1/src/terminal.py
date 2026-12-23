"""Union of early first violations with a conditional sample of terminal ones."""
from fractions import Fraction as Q
from collections import Counter
from hashlib import sha256
import lzma
from reentry import Adaptive,scale,errors,M,N,ORBIT,ROOT,lines
from forest import A

BASE=10000

def raw():
    data=lzma.decompress((ROOT/'data/terminal.txt.xz').read_bytes())
    assert sha256(data).hexdigest()=='1f63dd72788d70141eda8748464254f64643bb4250eeb783c809ecff31a93332'
    return data

def tables(data):
    rows=iter(data.splitlines())
    def take(tag):
        name,*items=next(rows).decode().split()
        assert name==tag
        return list(map(int,items))
    bad=[]
    for j in range(3,7):
        d,count=take('bad')
        assert d==j and count==A[j]-int(lines('depth8.txt')[j].split()[1])
        bad.append(count)
    entries,mass=take('entries')
    assert mass==2*(ORBIT//6)*sum(bad)
    for j in range(1,7):
        assert take('reverse')==[j,int(lines('backward.txt')[j].split()[4])]
    fw=lines('forward-hist.txt')
    err=errors(scale)
    out={}
    for t in range(1,30):
        d,p=take('forward')
        h=int(fw[t-1].split()[1])
        s=scale(t)
        assert d==t and p<=h and h*s<=(1+Q(1,2**26))**t*(p*s+3*err[t])
        if t<28:continue
        num=words=0
        cells={}
        while num<entries:
            d,e,j,m,c,b,v=take('bin')
            assert d==t and 0<=e<=17 and 0<=j<=BASE and 0<m<=c and 0<=b<=v
            assert j*v<=BASE*b<=(j+1)*v
            assert (e,j) not in cells
            cells[e,j]=(m,c,b*6*s,v*6*s)
            num+=m;words+=c
        assert num==entries and words==mass
        out[t+6]=cells
    assert next(rows,None) is None
    assert {k:v[:2] for k,v in out[34].items()}=={k:v[:2] for k,v in out[35].items()}
    return out

def envelope(cells,old):
    # At p=i/BASE, all ratios in box j<i are below p, all others >=p.
    b=Counter();v=Counter()
    for (e,j),(_,_,bad,total) in cells.items():
        b[j]+=bad
        v[j]+=total
    low=0;high=sum(v.values())
    for i in range(BASE+1):
        yield low*BASE+i*(high-old),i,low,high
        low+=b[i];high-=v[i]

def limit(t,cells,old,p):
    # In the relaxation, choose the biased prefixes from the high-ratio
    # bins first. Within the split bin take a common fraction of all rows.
    points=list(envelope(cells,old))
    j=p if points[p][3]>=old else p-1
    _,_,low,high=points[j]
    b,v=[sum(a[i] for (e,h),a in cells.items() if h==j) for i in (2,3)]
    assert high>=old>=high-v and v>0
    keep=Q(high-old,v)
    lower=sum(a[2] for a in cells.values())
    err=6*errors(scale)[t]*sum(a[1] for a in cells.values())
    upper=(1+Q(1,2**26))**t*(lower+err)
    return j,keep,upper,low+keep*b+upper-lower

def compute():
    tree=Adaptive()
    old={int(t[1]):int(t[3]) for s in lines('reentry.txt') if (t:=s.split())[0]=='radius'}
    mean=Q(ORBIT*(1+2*sum(A[1:7])//3),M)
    size=sum(m for lo,_,m in tree.rev[6] if lo>=32)
    mass=sum(lo*m for lo,_,m in tree.rev[6] if lo>=32)
    assert 14*mean<32 and size*10000<89*M and mass*5>3*ORBIT*(2*sum(A[1:7])//3)
    print('mean',mean,'size at least 32 certified',size,'nonempty mass at least',mass)
    for d,cells in tables(raw()).items():
        for k in range(d-5,d+1):
            assert tree.deduction(d,k)==0
            if k<d:assert int(lines('backward.txt')[d-k].split()[2])==0
        gain,p,low,high=max(envelope(cells,old[d]))
        extra=-((-gain)//BASE)
        raw_upper=int(lines('backward.txt')[d].split()[-1])*scale(d)+3*errors(scale)[d]
        deduction=old[d]+extra
        ratio=Q((6*raw_upper-deduction)*M,6*ORBIT*N)
        print('radius',d,'deduction',deduction,'gain',extra)
        print('cap',p,'low',low,'high',high,'overlap budget',old[d])
        print('ratio',ratio,float(ratio))
        assert p=={34:189,35:180}[d] and extra>0
        assert 0<ratio<Q({34:'0.075654691',35:'1.613120581'}[d])
        if d==34:print('conditional tail',float(1-ratio))
        j,keep,upper,add=limit(d-6,cells,old[d],p)
        lower_raw=int(lines('backward.txt')[d].split()[-1])*scale(d)
        floor=(6*lower_raw-old[d]-add)*M/(6*ORBIT*N)
        assert Q({34:'0.0756546899',35:'1.6131205656'}[d])<floor<ratio
        assert Q(gain,BASE)<=add<=upper
        assert (add-Q(gain,BASE))*M/(6*ORBIT*N)<Q('0.000000011')
        print('fractional split',j,'keep',keep,'terminal upper',upper)
        print('relaxed floor',floor,float(floor))
        for h in range(17):
            sub={key:a for key,a in cells.items() if key[0]>=h}
            value,rate,_,_=max(envelope(sub,old[d]))
            if h==5 and d==35:assert 770*gain<1000*value<771*gain
            print('level',h,'count',sum(a[0] for a in sub.values()),
                  'bad',sum(a[2] for a in sub.values()),'total',sum(a[3] for a in sub.values()),
                  'cap',rate,'gain numerator',value)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    compute()
