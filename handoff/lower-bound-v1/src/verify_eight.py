"""Streaming verification of the overlap certificate with all 96 stickers."""
from verify import ROOT, ALPHABET, action, slots

def check():
    points=list(slots())
    identity=bytes(range(96))
    p={}
    for a,x in enumerate(ALPHABET):
        t=bytes(points.index(action(a,s)) for s in points)
        assert sorted(t)==list(identity)
        p[x]=bytes.maketrans(identity,t)
    def effect(w):
        s=identity
        for x in w:s=s.translate(p[x])
        return s
    prev=''
    count=0
    with (ROOT/'build/eight.txt').open() as src:
        for line in src:
            left,right=line.rstrip('\n').split(' ')
            assert len(left)==8 and prev<left
            assert (len(right),right)<(8,left)
            assert effect(left)==effect(right)
            prev=left
            count+=1
    assert count==3895688
    print('Verified',count,'distinct length-eight rewrites on 96 stickers.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    check()
