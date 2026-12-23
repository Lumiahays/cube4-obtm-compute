"""Explicitly list all words affected through length seven, without DFAs."""
from itertools import product
from face_check import read,ROOT,ALPHABET,slots,action
from combined import rows

def test():
    patterns=read()
    forbidden={s.split()[0] for f in ('six','seven')
               for s in (ROOT/f'data/{f}.txt').read_text().splitlines()}
    ordinary=[s for s in ALPHABET if ALPHABET.index(s)//3%3!=1]
    order=lambda a,b: (ord(a)-97)//9!=(ord(b)-97)//9 or (ord(a)-97)//3<(ord(b)-97)//3
    texts={}
    for outer,chars in enumerate((ALPHABET,ordinary)):
        for n in range(3):
            texts[outer,n]=[''.join(p) for p in product(chars,repeat=n)
                            if not n or all(order(x,y) for x,y in zip(p,p[1:]))]
    counts=rows('face-counts.txt')
    for d in range(5,8):
        found=set()
        for w,_ in patterns:
            assert all(order(a,b) for a,b in zip(w,w[1:]))
            for i in range(d-len(w)+1):
                for a in texts[1,i]:
                    if a and not order(a[-1],w[0]):continue
                    for b in texts[0,d-len(w)-i]:
                        if b and not order(w[-1],b[0]):continue
                        x=a+w+b
                        if not any(x[k:l] in forbidden for l in range(3,d+1)
                                   for k in range(l-2)):found.add(x)
        assert len(found)==counts[d][1]-counts[d][2]
        print('enumerated',d,len(found))
    s=list(slots())
    moves={c:[s.index(action(j,t)) for t in s] for j,c in enumerate(ALPHABET)}
    def effect(w):
        v=list(range(96))
        for c in w:v=[moves[c][i] for i in v]
        return v
    def colors(w):
        b=effect(w)
        return [(a,p[a]>0) for p,a in (s[b.index(i)] for i in range(96))]
    x,y='aeiknc','ekni'
    assert [x,y] in patterns and colors(x)==colors(y) and colors('d'+x)!=colors('d'+y)
    a,b=effect(x),effect(y)
    r=[b.index(j) for j in a]
    assert all(r[r[i]]==i for i in range(96)) and sum(i!=j for i,j in enumerate(r))==8
    assert all(colors(''.join(p))!=colors(y) for n in range(4) for p in product(ALPHABET,repeat=n))
    print('The example has distance four in the reference-corner frame.')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    test()
