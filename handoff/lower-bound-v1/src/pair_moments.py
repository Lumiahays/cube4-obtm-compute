"""Two-site marginals on the 276 unordered pairs of centre slots."""
from itertools import combinations
from centres import P
from verify import action
from forest import A,lines

pairs=list(combinations(range(24),2))
def physical(i):
    return next(j for j,t in enumerate(P[i]) if abs(t)==3)

axial=[(i,j) for i,j in pairs if physical(i)==physical(j)]
diagonal=[(i,j) for i,j in axial if sum(abs(a-b) for a,b in zip(P[i],P[j]))==4]
assert len(axial)==84 and len(diagonal)==12

def table(perm):
    return [pairs.index(tuple(sorted((perm[i],perm[j])))) for i,j in pairs]

def vectors():
    # Sum over all six start labels. A pair contributes iff its two
    # slots currently have the same label.
    transitions=[table([P.index(action(a,(p,0))[0]) for p in P]) for a in range(27)]
    f={9:[6*int(x in axial) for x in pairs]}
    for d in range(33):
        v=[sum(x for j,x in zip(f,t) if j//3!=2) for t in zip(*f.values())]
        b=4*A[d] if d else 6
        assert sum(v)==84*b and 0<=min(v)<=max(v)<=b
        yield v
        nxt=[[0]*276 for _ in range(9)]
        for j,row in f.items():
            for a,t in enumerate(transitions):
                if a//9==j//3 and j>=a//3:continue
                dest=nxt[a//3]
                for i,x in enumerate(row):dest[t[i]]+=x
        f=dict(enumerate(nxt))


def coefficients(name,keys):
    out={}
    for line in lines(name):
        i,n,*row=map(int,line.split())
        assert i not in out and n>0
        assert len(row)==276 and 0<=min(row)<=max(row)<=n and sum(row)==72*n
        # Pulling back 3 copies of K_8 minus a matching preserves degree six.
        degree=[0]*24
        for (x,y),z in zip(pairs,row):
            degree[x]+=z
            degree[y]+=z
        assert degree==[6*n]*24
        out[i]=(n,row)
    assert set(out)==set(keys)
    return out

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def extrema(v,b):
    # At least 12 edges of any image of the graph are axial, applying
    # the same bound to the *initial* colouring. The lower envelope
    # also follows by averaging the pointwise minimum over all starts.
    same=sorted(x for x,p in zip(v,pairs) if p in axial)
    other=sorted(x for x,p in zip(v,pairs) if p not in axial)
    lo=min(sum(same[:j])+sum(other[:72-j]) for j in range(12,73))
    return max(12*b,lo),sum(sorted(v)[-72:])

def moments(tree):
    exact=coefficients('boundary-pairs.txt',[*range(3,9),*range(-9,-4)])
    padded=coefficients('padded.txt',range(3,13))
    f=list(vectors())
    spans=[extrema(v,6 if t==0 else 4*A[t]) for t,v in enumerate(f)]
    return moment_ranges(tree,exact,padded,spans,f,12,72)

def moment_ranges(tree,exact,padded,spans,f,minimum,maximum):
    result={}
    for k in range(3,36):
        low=high=0
        for i in range(3,k+1):
            v=f[k-i]
            lo,hi=spans[k-i]
            c=tree.c[i]
            if c:
                n,row=padded[i]
                assert n>=c
                value=dot(v,row)
                cl=max(c*lo,value-(n-c)*hi)
                ch=min(c*hi,value-(n-c)*lo)
                assert cl<=ch
                if i in exact:
                    assert exact[i][0]==c
                    s=dot(v,exact[i][1])
                    assert cl<=s<=ch
                    cl=ch=s
                low+=cl
                high+=ch
            d=tree.dead[i]
            if -i in exact:
                assert exact[-i][0]==d
                s=dot(v,exact[-i][1])
                assert d*lo<=s<=d*hi
                low-=s
                high-=s
            else:
                low-=d*hi
                high-=d*lo
        result[k]=max(low,minimum*6*tree.h[k]),min(high,maximum*6*tree.h[k])
        assert result[k][0]<=result[k][1]
    return result

if __name__=='__main__':
    from forest import Forest
    tree=Forest()
    for k,(l,h) in moments(tree).items():
        print(k,6*tree.h[k],l,h)
