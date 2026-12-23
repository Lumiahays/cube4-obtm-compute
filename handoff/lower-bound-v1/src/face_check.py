"""Check face-dependent substitutions directly on the 96 sticker slots."""
from collections import Counter
from hashlib import sha256
import lzma,sys
from verify import ROOT,ALPHABET,slots,action

def read():
    raw=lzma.decompress((ROOT/'data/face-rules.txt.xz').read_bytes())
    assert sha256(raw).hexdigest()=='2ea4e50f471d93124c6d7482ef1f4909d16d23711c208e7075433c6fe6f55175'
    return [line.split() for line in raw.decode().splitlines()]

def filter_rules():
    banned={r.split()[0] for r in (ROOT/'data/six.txt').read_text().splitlines()}
    kept={}
    candidates=(ROOT/'build/face-candidates.txt').read_text().splitlines()
    for s in sorted(candidates,key=lambda x:(len(x.split()[0]),x)):
        a,b=s.split()
        if any(a[i:j] in banned for j in range(3,len(a)+1) for i in range(j-2)):continue
        # An earlier permitted occurrence at the start already suffices.
        if any(a[:j] in kept for j in range(1,len(a)+1)):continue
        kept[a]=b
    for a,b in sorted(kept.items()):print(a,b)

def check():
    pieces=list(slots())
    plain=bytes(range(96))
    face=bytes(96+2*i+(p[i]>0) if sum(abs(t)==3 for t in p)==1 else j
               for j,(p,i) in enumerate(pieces))
    assert len(pieces)==96 and sorted(Counter(face).values())==[1]*72+[4]*6
    turns={c:bytes.maketrans(plain,bytes(pieces.index(action(a,s)) for s in pieces))
           for a,c in enumerate(ALPHABET)}
    def effect(w):
        out=plain
        for c in w:out=out.translate(turns[c])
        back=bytearray(96)
        for i,j in enumerate(out):back[j]=face[i]
        return out,back
    for a,c in enumerate(ALPHABET):
        if a//3%3!=1:
            out,_=effect(c)
            assert all(len({face[out[j]] for j,v in enumerate(face) if v==i})==1 for i in range(96,102))
    counts=Counter()
    types=Counter()
    prev=''
    for w,r in read():
        assert prev<w and (len(r),r)<(len(w),w) and len(w)<=6
        prev=w
        a,b=effect(w);x,y=effect(r)
        assert a!=x and b==y
        counts[len(w)]+=1
        types[len(w),len(r)]+=1
    assert types=={(5,5):804,(6,4):545,(6,5):4422,(6,6):27967}
    print('verified',sorted(counts.items()),sorted(types.items()))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    if sys.argv[1:]==['filter']:filter_rules()
    else:check()
