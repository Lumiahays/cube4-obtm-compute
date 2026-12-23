"""Compare exact projection energies on balanced partitions."""
from fractions import Fraction as Q
from itertools import permutations,product
from direction import profiles,weights
from directional import weighted_bytes,cells,A,ORBIT,M
from pair_moments import pairs,axial,diagonal,dot,P,table
from test_extensions import target_orbit

p=Q(7,23)
p2=p*Q(6,22)
p3=p*Q(6*5+16*7,22*21)
eigen=p-2*p2+p3
def degrees(w):
    v=[0]*24
    for (i,j),x in zip(pairs,w):
        v[i]+=x
        v[j]+=x
    return v

def variance(w):
    sq=dot(w,w)
    adjacent=sum(x*x for x in degrees(w))-2*sq
    disjoint=sum(w)**2-sq-adjacent
    return sq*p+adjacent*p2+disjoint*p3-(sum(w)*p)**2

def check():
    w=weights()
    assert min(w)==0 and max(w)==19 and sum(w)==1648
    old=[int(e in axial and e not in diagonal) for e in pairs]
    freq=cells(weighted_bytes().decode().splitlines()[0].split()[1:])
    assert sum((x-p*sum(w))**2*a for x,a in freq)==M*variance(w)
    masks=[(1<<i)|(1<<j) for i,j in pairs]
    assert {sum(x for x,e in zip(w,masks) if any(c&e==e for c in s))
            for s in target_orbit()}=={379,383,385}
    transforms=[]
    for perm in permutations(range(3)):
        for sign in product((1,-1),repeat=3):
            tr=table([P.index(tuple(s*a[i] for i,s in zip(perm,sign))) for a in P])
            assert ([w[i] for i in tr]==w)==(perm[2]==2)
            transforms.append((perm[2],tr))
    for n,v in enumerate(profiles(),1):
        b=2*ORBIT*sum(A[1:n+1])//3
        u=[7*b-23*x for x in v]
        assert sum(v)==84*b and degrees(u)==[0]*24
        assert all([u[i] for i in tr]==u for a,tr in transforms if a==2)
        if n<9:continue
        # u is -23 times the unnormalised correlation vector.
        # The same common divisor cancels in all ratios below.
        best=Q(dot(u,u),eigen)
        symmetric=[sum(u[tr[i]] for _,tr in transforms) for i in range(276)]
        free=Q(dot(symmetric,symmetric),48**2*eigen)
        previous=Q(dot(old,u)**2,variance(old))
        actual=Q(dot(w,u)**2,variance(w))
        assert 0<previous<=free<best and previous<actual<=best
        assert (actual>free)==(n>=14)
        if n==18:
            assert actual>Q('0.9973')*best and previous<Q('0.9324')*best
        print(n,'old',float(previous/best),'axis-free',float(free/best),
              'rounded',float(actual/best),'gain factor',float(actual/previous))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    check()
