"""State machine for opposite pairs and exact sizes of the endpoint sets."""
from centres import P, mapping, bitset
from verify import action
from math import comb

M = comb(24,8)*comb(16,8)
base = frozenset(bitset(i for i,p in enumerate(P) if abs(p[a])==3) for a in range(3))
def mover(letter):
    return mapping(lambda x,y,z:action(letter,((x,y,z),0))[0])
moves = [mover(a) for a in range(27)]
def balls():
    ball = base
    for _ in range(4):
        yield ball
        ball = ball.union(f(x) for f in moves for x in ball)

def table(ball):
    states = [base]
    # Iterate over the growing list, adding previously unseen nonempty states.
    for s in states:
        row = []
        for f in moves:
            y = frozenset(f(x) for x in s) & ball
            if y and y not in states:
                states.append(y)
            row.append(states.index(y) if y else -1)
        yield row

def capacity(ball):
    two = three = 0
    for x in ball:
        for y in ball:
            if not x&y:
                two += 1
                three += ((1<<24)-1-x-y) in ball
    return 3*len(ball)*comb(16,8)-3*two+three

if __name__=='__main__':
    for ball in list(balls())[:2]:
        rows=list(table(ball))
        print(len(rows))
        for row in rows:
            print(*row)
