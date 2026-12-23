"""Independently check unmarked marginals and very short marked kernels."""
from collections import Counter
from pathlib import Path
from array import array
from sos import modes,layout,Kernel,geometry,sizes
from spectrum import kernel
from verify import slots as stickers,action,ALPHABET

def verify():
    # Direct 96-sticker action on all marks through length five.
    words=[]
    for f in ('data/six.txt','build/face-rules.txt'):
        for line in Path(f).read_text().splitlines():
            w=line.split()[0]
            if len(w)<=5:words.append(w)
    assert Counter(map(len,words))=={k:sizes[k] for k in range(3,6)}
    s=list(stickers())
    perm={c:bytes.maketrans(bytes(range(96)),bytes(s.index(action(i,v)) for v in s))
          for i,c in enumerate(ALPHABET)}
    indices={}
    for t,k in zip('CWK',[1,2,3]):
        indices[t]=[i for i,(p,a) in enumerate(s) if sum(abs(v)==3 for v in p)==k
                    and p!=(-3,-3,-3) and (k==3 or a==next(l for l,v in enumerate(p) if abs(v)==3))]
    maps={t:[] for t in indices}
    for w in words:
        f=bytes(range(96))
        for c in w:f=f.translate(perm[c])
        for t,ix in indices.items():
            dest=[s[i] if t=='K' else s[i][0] for i in ix]
            back=[None]*len(ix)
            for j,i in enumerate(ix):
                back[dest.index(s[f[i]] if t=='K' else s[f[i]][0])]=j
            maps[t].append(back)
    for a,b in modes:
        pts,_,_=layout(a,b)
        row={p:i for i,p in enumerate(pts)}
        m=len(pts)
        arr=array('I',[0])*(3*m*m)
        for w,p,q in zip(words,maps[a],maps[b]):
            base=(len(w)-3)*m*m
            for r,(i,j) in enumerate(pts):
                arr[base+r*m+row[p[i],q[j]]]+=1
        with open('build/mark-'+a+b+'.bin','rb') as f:
            assert arr.tobytes()==f.read(len(arr)*4)
        print('checked short marks',a+b)
    # Independent packed Python integers for all ordered wing pairs, depth 35.
    _,typ,move,_=geometry('WWo')
    _,tab,lab,_=next(kernel(typ,move,[35]))
    q=Kernel('W','W')
    assert lab==list(q.col) and [x for row in tab for x in row]==q.data[:len(tab)*len(lab)]
    print('checked WW total',len(tab)*len(lab))

if __name__=='__main__':verify()
