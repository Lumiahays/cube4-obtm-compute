"""Compare the transposed turns with the sticker model."""
from centres import P
from verify import ROOT,action

if not __debug__:raise SystemExit('Enable assertions')
rows=(ROOT/'build/turns.txt').read_text().splitlines()
actual={}
for row in rows:
    a,x,y,z,i,j,k=map(int,row.split())
    actual[a,(x,y,z)]=(i,j,k)
expected={(a,p):action(a,(p,0))[0] for a in range(27) for p in P}
assert len(rows)==648 and actual==expected
print('All 648 centre images match the sticker model.')
