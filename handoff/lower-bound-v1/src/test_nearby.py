"""Independent unquotiented forward check at all 23 relevant lengths."""
from nearby import act,model,root,syllables

def check():
    groups,v,rets=model()
    states=sorted(x for g in groups for x in g)
    assert len(groups)==793 and len(states)==9730
    rank={x:i for i,x in enumerate(states)}
    assert len(rank)==len(states)
    owner={x:h for h,g in enumerate(groups) for x in g}
    total=len(states)
    # Keep the last axis explicitly. No symmetry or reverse transitions.
    ops=[]
    for a in range(3):
        for d,block in syllables(a):
            moveset=[]
            for j,x in enumerate(states):
                for f in block:x=act(f,x)
                if x in rank:moveset.append((j,rank[x]))
            ops.append((a,d,moveset))
    rows=[[[0]*total for a in range(3)] for _ in range(24)]
    for d in range(24):
        free=[]
        for a in range(3):
            aa=rows[d][(a+1)%3]
            bb=rows[d][(a+2)%3]
            z=[x+y for x,y in zip(aa,bb)]
            if d==0:z[rank[root]]=1
            free.append(z)
        assert free[2]==[v[d][owner[x]] for x in states]
        for a,t,edges in ops:
            if t+d>23:continue
            dest=rows[d+t][a]
            src=free[a]
            for j,l in edges:dest[l]+=src[j]
    print('Checked all 9,730 unlabelled inputs at lengths 0 through 23.')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    check()
