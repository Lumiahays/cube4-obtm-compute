"""Small, independent checks of the sorted-count argument and its inputs."""
from collections import Counter
from masks import moves,base
from test_extensions import target_orbit
from rearrange import M,lines,distributions,first_bad,lower,ORBIT
from verify import ALPHABET

def direct(reverse):
    start=target_orbit() if reverse else {tuple(sorted(base))}
    f=Counter((x,-1) for x in start)
    reached=Counter()
    fname='reverse-hist.txt' if reverse else 'forward-hist.txt'
    for d in range(1,4):
        if not reverse:reached.clear()
        new=Counter()
        for (s,last),v in f.items():
            for a,perm in enumerate(moves):
                if last>=0 and last//9==a//9 and last//3>=a//3:continue
                x=tuple(sorted(perm(m) for m in s))
                new[x,a]+=v
                if a//9!=2:reached[x]+=v
        f=new
        raw=Counter(reached.values())
        bins=Counter({0:64*(M-6*len(reached))})
        for value,num in raw.items():
            bits=max(0,value.bit_length()-8)
            bins[128*bits+(value>>bits)]+=6*64*num
        observed=dict(tuple(map(int,p.split(':'))) for p in lines(fname)[d-1].split()[2:])
        assert observed==bins
    print(fname,'first three full distributions agree')

def minimal():
    rules={l.split()[0] for l in lines('six.txt')}
    counts=[0]*5
    def visit(w,prev):
        if len(w)>=3 and (w in rules or w[:3] in rules or w[-3:] in rules):
            if not ((w[:3] in rules and len(w)==4 and (ord(w[2])-97)//9!=prev//9)
                    or (w[1:] in rules and (ord(w[0])-97)//9!=(ord(w[1])-97)//9)):
                counts[len(w)]+=1
        if len(w)==4:return
        for a,c in enumerate(ALPHABET):
            if prev>=0 and a//9==prev//9 and prev//3>=a//3:continue
            visit(w+c,a)
    visit('',-1)
    assert counts[3:]==[int(x.split()[1]) for x in lines('minimal8.txt')[:2]]
    print('minimal complete factors',counts[3:])

def greedy():
    # Build a step profile of the available mass in decreasing order.
    # Fill bins from their lower endpoint up to the exact total, largest first.
    fw,bw=distributions(False),distributions(True)
    hits=first_bad([int(l.split()[1]) for l in lines('depth8.txt')])
    patterns={int(i):int(v) for i,v,_ in map(str.split,lines('minimal8.txt'))}
    profiles={}
    for t,f in fw.items():
        spare=f.total-f.low[-1]
        profile=Counter()
        index=0
        for lo,hi,count in f.bins:
            inc=min(spare,count*(hi-lo))
            spare-=inc
            width=hi-lo
            full,rem=divmod(inc,width) if width else (0,0)
            profile[index]+=lo
            profile[index+count]-=lo
            profile[index]+=width
            profile[index+full]-=width
            profile[index+full]+=rem
            profile[index+full+1]-=rem
            index+=count
        assert spare==0 and index==M
        profiles[t]=profile
    for d in (34,35):
        for k in range(3,d):
            changes=Counter()
            for i,v in patterns.items():
                if i<=k:
                    for j,x in profiles[k-i].items():changes[j]+=x*v
            costs={}
            j=0
            for cost,_,c in bw[d-k]:
                costs[j]=cost
                j+=c
            result=level=price=pos=0
            remaining=6*hits[k]
            for x in sorted(changes.keys()|costs.keys()):
                used=min(remaining,(x-pos)*level)
                result+=price*used
                remaining-=used
                pos=x
                price=costs.get(x,price)
                level+=changes[x]
            assert remaining==0 and result==lower(d,k,hits,patterns,fw,bw)
    print('all positive suffix budgets agree with independent greedy fill')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    direct(False)
    direct(True)
    minimal()
    greedy()
