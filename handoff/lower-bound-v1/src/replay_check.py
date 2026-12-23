"""Verify all sampled endpoints and all chosen shortlex witnesses independently."""
from collections import Counter
import sys
from itertools import combinations
from hashlib import sha256
from verify import ROOT,slots,action,ALPHABET
from test_extensions import target_orbit
from spectrum import pieces
from face_check import read

def read_scores(integer=False):
    # Independent, destination-first lookup for the preselected threshold.
    src=iter((ROOT/'build/score-input.txt').read_text().splitlines())
    def table(mode):
        label,n,m=next(src).split()
        assert label==mode
        cols=[list(map(int,next(src).split())) for _ in range(int(n))]
        assert all(len(x)==int(m) for x in cols)
        return list(zip(*cols))
    single,cc,ww,cw=map(table,('W','CC','WW','CW'))
    wp=[[0]*24 for _ in range(24)]
    cp=[[0]*6 for _ in range(6)]
    for k,(i,j) in enumerate(combinations(range(24),2)):wp[i][j]=wp[j][i]=k
    from itertools import combinations_with_replacement
    for k,(i,j) in enumerate(combinations_with_replacement(range(6),2)):cp[i][j]=cp[j][i]=k
    def test(w,c):
        s=0;k=0
        for i in range(24):
            s+=single[i][w[i]]
            x,y=wp[w[i]],cp[c[i]]
            for j in range(i+1,24):
                s+=ww[k][x[w[j]]]+cc[k][y[c[j]]]
                k+=1
            a,b=i*24,c[i]*24
            for j in range(24):s+=cw[a+j][b+w[j]]
        return s if integer else s<=-997483
    return test

def main(fresh,block=False):
    old={tuple(map(int,l.split())) for l in (ROOT/'data/bridge-samples.txt').read_text().splitlines()
         if l.startswith('1 ')}
    assert len(old)==384
    if fresh:old=set(range(200,392))
    if block:old=set(range(96))
    score=read_scores(integer=block) if fresh else None
    rules=dict(read())
    orbit=target_orbit()
    pts=list(slots())
    plain=bytes(range(96))
    turns={c:bytes(pts.index(action(m,s)) for s in pts) for m,c in enumerate(ALPHABET)}
    # bytes.translate needs a 256-byte table.
    turns={c:bytes.maketrans(plain,t) for c,t in turns.items()}
    def effect(w):
        p=plain
        for c in w:p=p.translate(turns[c])
        return p
    centers=[pts.index(s) for s in pts if sum(abs(x)==3 for x in s[0])==1]
    tags=bytearray(plain)
    for i in centers:
        x,j=pts[i]
        tags[i]=96+2*j+(x[j]>0)
    def visible(p):
        dst=bytearray(96)
        for i,j in enumerate(p):dst[j]=tags[i]
        return dst
    masks=[0]*96
    for i,k in enumerate(centers):masks[k]=1<<i
    axes=[[i for i in centers if (tags[i]-96)//2==j] for j in range(3)]
    wing=[x for x,_ in pieces('W')]
    which={i:wing.index(x) for i,(x,j) in enumerate(pts) if x in wing}
    marker=[next(i for i in which if which[i]==j) for j in range(24)]
    def edge(x):return tuple(t if abs(t)==3 else 0 for t in x)
    twins=[(i,j) for i,j in combinations(range(24),2) if edge(wing[i])==edge(wing[j])]
    assert len(twins)==12
    eid=[next(i for i,p in enumerate(twins) if j in p) for j in range(24)]
    def endpoint(p):
        assert tuple(sorted(sum(masks[p[i]] for i in g) for g in axes)) in orbit
        dest=[which[p[i]] for i in marker]
        assert (dest[0],dest[2],dest[8])==(2,8,0)
        separate=all(eid[dest[i]]!=eid[dest[j]] for i,j in twins)
        if not fresh:return separate,False
        w=[0]*24
        for i,j in enumerate(dest):w[j]=i
        v=visible(p)
        return separate,score(w,[v[i]-96 for i in centers])
    bad={(x,y) for i,x in enumerate(ALPHABET) for j,y in enumerate(ALPHABET)
         if i//9==j//9 and i//3>=j//3}
    width2=set(ALPHABET[i] for i in range(27) if i//3%3==1)
    if block:
        verify=iter((ROOT/'build/band-repeat.txt').read_text().splitlines())
    path='block-new' if block else 'validation' if fresh else 'replayed'
    witness_path='block-witnesses' if block else 'validation-witnesses' if fresh else 'hit-witnesses'
    cert=iter((ROOT/'build'/(witness_path+'.txt')).read_text().splitlines())
    lines=iter((ROOT/'build'/(path+'.txt')).read_text().splitlines())
    label=next(cert)
    while label:
        _,radius,run,count=label.split()
        header=tuple(map(int,next(lines).split()))
        if fresh:
            m,d,j,seed,cut,idx,b,L,R,total=header
            expected=(1350512+j,1048576,262144) if block else (1350000+j,524288,65536)
            assert (m,d,cut)==(1,35,18) and (seed,L,R)==expected
            old.remove(j)
        else:old.remove(header)
        assert (radius,run,count)==tuple(str(header[i]) for i in (1,2,9))
        witness={}
        for label in cert:
            if label.startswith('group '):break
            h,stage,offset,length,rhs=label.split(' ')
            h=int(h)
            assert 0<=h<int(count) and h not in witness
            witness[h]=(int(stage),int(offset),int(length),rhs)
        else:label=None
        stats=Counter()
        sample=sha256()
        for h in range(int(count)):
            w=next(lines)
            assert 18<=len(w)<=int(radius) and not any(x in bad for x in zip(w,w[1:]))
            sample.update((w+'\n').encode())
            p=effect(w)
            separate,rare=endpoint(p)
            if block:
                if h not in witness:
                    v,cc,ww,cw,*_=map(int,next(verify).split())
                    assert v==j and cc+ww+cw==rare
                rare=rare<=-997483
            if rare:stats['low']+=1
            if separate:stats['all_split']+=1
            if h not in witness:
                stats[0]+=1
                if separate:stats['split']+=1
                if rare:stats['kept_low']+=1
                continue
            stage,i,k,r=witness[h]
            assert 0<=i<=len(w)-k and 1<=stage<=6
            l=w[i:i+k]
            assert (len(r),r)<(k,l)
            a,b=effect(l),effect(r)
            if stage<=3:
                assert a==b and stage==max(1,k-5) and k<=8
            else:
                assert k<=6 and all(a[j]==b[j] for j in range(96) if j not in centers)
                assert a!=b
                if stage<=5:
                    assert rules[l]==r and (stage==4)==width2.isdisjoint(w[:i])
                else:assert rules.get(l)!=r
            alt=w[:i]+r+w[i+k:]
            assert visible(effect(alt))==visible(p)
            stats[stage]+=1
            if len(r)<k:stats['shorter']+=1
            if i<18<i+k:stats['across']+=1
            if stage>=5:
                print('witness',radius,run,h,stage,w,i,k,r)
        assert sum(stats[j] for j in range(7))==int(count)
        if fresh:print('fixed',radius,run,stats['low'],stats['kept_low'])
        print('sample',radius,run,count,*(stats[j] for j in range(7)),
              stats['shorter'],stats['across'],stats['all_split'],stats['split'],sample.hexdigest())
    assert not old and next(lines,None) is None
    if block:assert next(verify,None) is None
if __name__=='__main__':
    main(sys.argv[1:] in (['fresh'],['block']),sys.argv[1:]==['block'])
