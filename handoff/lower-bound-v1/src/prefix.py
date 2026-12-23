"""Count disjoint prefixes with first forbidden ending and intact axis partition."""
from verify import ROOT, ALPHABET
from masks import base, moves
from array import array

def first_hits():
    safe=[a for i,a in enumerate(ALPHABET) if {moves[i](x) for x in base}==base]
    assert len(safe)==21
    forbidden=set()
    for name in ['six.txt','seven.txt']:
        for line in (ROOT/'data'/name).read_text().splitlines():
            w=line.split()[0]
            if all(a in safe for a in w):
                forbidden.add(w)
    prefixes={w[:i] for w in forbidden for i in range(len(w))}
    prefixes.update(safe)
    index={p:i for i,p in enumerate(sorted(prefixes))}
    edges=[]
    blocked=[]
    for p in index:
        row=array('i')
        bad=0
        for a in safe:
            if p:
                i,j=ord(p[-1])-97,ord(a)-97
                if i//9==j//9 and i//3>=j//3:continue
            w=p+a
            while w not in index and w not in forbidden:w=w[1:]
            if w in forbidden: bad+=1
            else: row.append(index[w])
        edges.append(row)
        blocked.append(bad)
    old=[0]*len(index)
    old[0]=1
    for d in range(1,36):
        nxt=[0]*len(old)
        count=0
        for i,v in enumerate(old):
            if not v:continue
            count+=blocked[i]*v
            for j in edges[i]:nxt[j]+=v
        print(d,count)
        old=nxt
if __name__=='__main__':
    first_hits()
