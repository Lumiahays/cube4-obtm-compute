"""An integer weight for each pair, from the reverse walk at radius 18."""
from test_extensions import target_orbit
from masks import moves
from pair_moments import pairs
from tilted import A, ORBIT, M, unit, WEIGHT

def profiles():
    masks=[(1<<i)|(1<<j) for i,j in pairs]
    orbit=target_orbit()
    tr=[[masks.index(f(x)) for x in masks] for f in moves]
    init=[6*sum(any(e&c==e for c in s) for s in orbit) for e in masks]
    f={27:init}
    total=[0]*276
    for n in range(1,28):
        nxt=[[0]*276 for _ in range(27)]
        for a,p in enumerate(tr):
            allowed=[v for j,v in f.items() if j//9!=a//9 or j//3<a//3]
            for i,x in enumerate(zip(*allowed)):
                nxt[a][p[i]]=sum(x)
        f=dict(enumerate(nxt))
        total=[s+sum(f[j][i] for j in range(18)) for i,s in enumerate(total)]
        yield total

def weights():
    v=list(profiles())[17]
    base=2*ORBIT*sum(A[1:19])//3
    diff=[7*base-23*t for t in v]
    return [6+(20*x+diff[0])//(2*diff[0]) for x in diff]

def params(n):
    # The average is only used to choose an integer multiplier.
    mean=2*ORBIT*sum(A[1:n+1])//(3*M*unit(n))
    w=WEIGHT[35][n-9] if n>=9 else 0
    return mean,w

if __name__=='__main__':
    print(*weights())
    for n in range(1,28):print(*params(n))
