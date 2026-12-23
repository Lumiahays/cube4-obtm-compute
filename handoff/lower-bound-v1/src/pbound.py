"""Certified projection bound for P. No estimated path frequencies are inputs."""
from fractions import Fraction as Q
from math import comb
from rearrange import lines,A,M,N

J=N*288//(12144*M)
unit=2**24
R=2**16
B=unit*4096
def errors(cut):
    e=q=r=0
    for d in range(1,36):
        s=16**max(0,d-cut)
        old=16**max(0,d-cut-1)
        g=2*e+(old>1)
        e,q,r=9*g+q+s-old,27*g+r+s-old,27*g+s-old
        yield d,(s,e)
def ratio(n,d,digits=9):
    return -(-n*10**digits//d)
def verify():
    ex=dict(errors(10))
    full=dict(errors(13))
    centre={int(v[1]):int(v[2]) for row in lines('triple.txt') if (v:=row.split())[0]=='witness'}
    assert all(centre[d]==0 for d in range(1,10))
    ps={}
    for row in lines('psuffix.txt'):
        d,lo,hi,k,root,mass=map(int,row.split())
        assert 19<=d<=29 and 0<=lo<=root<=hi and k==max(0,hi.bit_length()-16)
        s,e=ex[d]
        # Continuations summed over the labelled partition space, with factor 64.
        true=64*288*sum(A[1:d+1])*2//3
        assert s*mass<=true<=s*mass+64*M*2*e
        a,b=full[d]
        l=centre[d]*a*48;u=l+(3*b+1)*48
        assert 3*root*s<=2*u and 3*(root*s+2*e)>=2*l
        ps[d]=lo,hi,k
    assert len(ps)==11
    rows={}
    alive={}
    empty=0
    for row in lines('pfront.txt'):
        tag,d,n,t,m,k=row.split()
        d,n,t,m,k=map(int,(d,n,t,m,k))
        assert tag=='depth' and d==len(rows)+1
        predicted=sum(comb(3,j)*3**j*(1 if d==j else 2*alive[d-j])
                      for j in range(1,min(d,3)+1))
        assert predicted==n and 0<=k<=t<=n and m<=n-t<=6072*m
        if d<6:assert t==n
        if d>=14:assert t==0
        alive[d]=t;rows[d]=(n-t,m)
        if d>=10:empty+=n
    assert len(rows)==16
    # Each active word may end immediately or start a new axis block.
    assert 1+3*sum(n+rows[d][0]*(2*sum(A[1:36-d])//3) for d,n in
                    ((j,alive[j]+v[0]) for j,v in rows.items()))==sum(A)
    loC=hiC=loJ=hiJ=0
    for d,row in enumerate(lines('pdot.txt'),6):
        j,k,n,m,y,z,peak,targets=map(int,row.split())
        assert d==j and (n,m)==rows[d] and 0<peak<=m<=k*peak and 0<=targets<=48
        r=35-d
        low,high,bits=ps[r]
        assert (low>>bits)*m<=z<=(high>>bits)*m
        assert (low>>bits)*n<=y<=(high>>bits)*n
        s,e=ex[r]
        size=s<<bits;err=size-s+2*e
        loC+=3*y*size;hiC+=3*(y*size+n*err)
        loJ+=3*z*size;hiJ+=3*(z*size+m*err)
        print('depth',d,'cells',k,'J_upper_scaled_1e9',ratio(3*(z*size+m*err),2*J))
    assert d==16
    hiC+=3*empty;hiJ+=3*empty
    s,e=full[35]
    old=centre[35]*48*s
    assert loC<=old+48*(3*e+1) and old<=hiC
    print('centres_interval',loC,hiC,'control',old,old+48*(3*e+1))
    print('maximum_empty_correction',3*empty)
    print('cap_expression_floor_scaled_1e9',loJ*10**9//(2*J))
    upper=hiJ//2
    print('joint_upper',upper,'relative_scaled_1e9',ratio(upper,J))
    coarse=int(next(row.split()[1] for row in lines('tail-bounds.txt') if row.startswith('words_upper ')))
    assert upper<coarse
    print('old_joint_upper',coarse,'gain_ppm',(coarse-upper)*10**6//coarse)
    # One placement from each score column, independently relaxed.
    parts=[int(x) for x in lines('pcolumns.txt')[0].split()]
    assert len(parts)==4 and all(v<0 for v in parts)
    xmax=-925000-sum(parts)
    per=R*B+R+xmax-1
    print('max_gap',xmax,'per_word_upper',per)
    print('P_upper',per*upper,'normalizer',R*unit*J,'relative_scaled_1e9',ratio(per*upper,R*unit*J))
    print('old_P_upper',per*coarse,'relative_scaled_1e9',ratio(per*coarse,R*unit*J))
if __name__=='__main__':verify()
