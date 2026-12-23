"""Build a deterministic centre tracker. Preserve pair positions until first exit."""
from masks import base, balls, moves

def tracker(domain):
    states=[base]
    ids={base:0}
    rows=[]
    for s in states:
        row=[]
        for f in moves:
            t=frozenset(f(x) for x in s)&domain
            if t and t not in ids:
                ids[t]=len(states)
                states.append(t)
            row.append(ids.get(t,-1))
        rows.append(row)
    return states,rows

def expanded():
    b=list(balls())
    return b[2].union(x for x in b[3]-b[2] if sum(f(x) in b[2] for f in moves)>=4)

if __name__=='__main__':
    import sys
    domain=expanded() if sys.argv[1]=='expanded' else list(balls())[int(sys.argv[1])]
    states,rows=tracker(domain)
    print(len(rows))
    for row in rows:print(*row)
