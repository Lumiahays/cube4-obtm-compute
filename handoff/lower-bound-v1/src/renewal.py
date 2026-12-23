"""Intersect a forbidden-language count with a joint centre orbit via reverse walks."""
from fractions import Fraction
from math import comb
from verify import ROOT,N,baseline

M=comb(24,8)*comb(16,8)

def first_bad(good):
    # Each bad word factors uniquely after the syllable containing the
    # first forbidden ending. Later syllables are unrestricted.
    a=baseline(35)
    b=[u-v for u,v in zip(a,good)]
    weights=(0,18,54,54)
    hits=[v-sum(weights[i]*b[k-i] for i in range(1,min(3,k)+1))
          for k,v in enumerate(b)]
    assert all(h>=0 for h in hits)
    for k,v in enumerate(b):
        assert v==hits[k]+sum(2*a[k-i]*hits[i]//3 for i in range(k))
    return hits

def check():
    lines=(ROOT/'data/backward.txt').read_text().splitlines()
    assert lines[0]=='orbit 288 exact 13 slots 130209920'
    assert len(lines)==36
    size=288
    known={int(w[1]):int(w[2]) for l in (ROOT/'data/triple.txt').read_text().splitlines()
           if (w:=l.split())[0]=='witness'}
    good=[int(l.split()[1]) for l in
          (ROOT/'data/protected.txt').read_text().splitlines()[:36]]
    assert len(good)==35+1
    hit=first_bad(good)
    a=baseline(35)
    error=q=r=0
    low=[0]
    upper=[0]
    for d,line in enumerate(lines[1:],1):
        n,mass,small,large,root=map(int,line.split())
        assert n==d and 0<=small<=large and 3*small<=2*root<=3*large
        scale=16**max(0,d-13)
        prev=16**max(0,d-14)
        rounding=scale-prev
        g=2*error+(prev>1)
        error,q,r=q+9*g+rounding,r+27*g+rounding,27*g+rounding
        ideal=64*size*(sum(a[:d+1])-1)//3
        assert 0<=ideal-scale*mass<=64*M*error
        # Count the same ordered pairs of endpoints from opposite ends.
        assert 6*root*scale <= size*(known[d]*scale+3*error+1)
        assert size*known[d]*scale <= 6*(root*scale+3*error)
        low.append(small*scale)
        upper.append(min(root*scale+3*error,(known[d]*scale+3*error+1)*size//6))
    # Limitation for every orbit (and orbit union) using a single
    # lower bound per suffix budget, uniformly over all input partitions.
    raw_min=next(int(w[2]) for l in (ROOT/'data/triple.txt').read_text().splitlines()
                 if (w:=l.split())[:2]==['minimum','35'])
    floor=Fraction(raw_min*16**(35-13)*M,6*N)
    ceiling_floor=floor-Fraction(sum(a)-sum(good),N)
    required=1+Fraction(sum(a),N)-floor
    print('universal floor for the counting expression',float(ceiling_floor))
    print('necessary unprojected word ratio below',float(required))
    assert ceiling_floor>Fraction('1.47285582') and required<Fraction('1.54245467')
    print('first offending syllable counts',*hit)
    for d in (34,35):
        deduction=sum(hit[k]*low[d-k] for k in range(1,d+1))
        ratio=Fraction((upper[d]-deduction)*M,N*size)
        print('radius',d,'upper',upper[d],'deduct',deduction)
        print('conditional upper',ratio,float(ratio))
        assert 0 < ratio < Fraction({34:'0.07822227',35:'1.67090986'}[d])
        if d==34: print('conditional tail lower',float(1-ratio))

if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable assertions')
    check()
