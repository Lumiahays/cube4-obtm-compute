"""Prove truncation and mass inequalities with unbounded Python integers."""
from fractions import Fraction
from verify import ROOT, N, baseline

def check(name,model,m,starts,exact):
    data=(ROOT/'data'/name).read_text().splitlines()
    header=data[0].split()
    assert int(header[1])==model and int(header[3])==exact
    assert int(header[7])==64*m and int(header[9])==64*starts
    error=q=r=0
    level=0
    reference=baseline(35)
    control={int(s.split()[1]):int(s.split()[3]) for s in
             (ROOT/'data/centres.txt').read_text().splitlines() if s.startswith('radius ')}
    found={}
    witness={0:(0,0)}
    for line in data[1:]:
        op,d,v,*rest=line.split()
        d,v=int(d),int(v)
        scale=16**max(0,d-exact)
        if op=='layer':
            level+=1
            assert level==d
            old=16**max(0,d-1-exact)
            trunc=scale-old
            g=2*error+(old>1)
            error,q,r=9*g+q+trunc,27*g+r+trunc,27*g+trunc
            ideal=(sum(reference[:d+1])-1)*starts*64//3
            assert 0<=ideal-v*scale<=error*m*64
        elif op=='witness':
            assert model==8 and d==level
            witness[d]=(v*scale,v*scale+3*error+1)
        else:
            assert op=='minimum' and d==level and d in (34,35)
            low=v*scale
            high=low+3*error+1
            if model==0:
                assert low<=control[d]<=high
            a,b=[Fraction(x*m,starts*N) for x in (low,high)]
            found[d]=a,b
            print(name,d,'raw bounds',low,high,'ratio',float(a),float(b))
    assert level==35 and len(found)==2
    if model==8:
        hits={int(i):int(v) for i,v in (s.split() for s in
              (ROOT/'data/prefix.txt').read_text().splitlines())}
        assert len(hits)==35 and len(witness)==36
        for d in (34,35):
            deduct=sum(hits[k]*witness[d-k][0] for k in range(1,d+1))
            ratio=Fraction((3*witness[d][1]-2*deduct)*m,3*starts*N)
            print('after disjoint prefixes',d,ratio,float(ratio))
            assert 0<ratio<=found[d][1]
            assert ratio < Fraction({34:'0.07966767',35:'1.70514043'}[d])
    return found

if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable assertions')
    check('control.txt',0,735471,3,11)
    results=check('triple.txt',8,9465511770,6,13)
    assert results[34][1]<Fraction('0.08009430')
    assert Fraction('1.71465958')<results[35][0]<results[35][1]<Fraction('1.71465976')
