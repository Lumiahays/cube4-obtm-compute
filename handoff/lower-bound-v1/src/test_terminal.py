"""Independent full-word test of the overlap inequality, including missed seams."""
from collections import Counter
from masks import moves,base
from verify import ROOT
from terminal import BASE,envelope,A

def step(x,j):
    return tuple(sorted(map(moves[j],x)))

def words(n,prev=-1,x=tuple(sorted(base)),s=''):
    yield s,x
    if not n:return
    for j,f in enumerate(moves):
        if prev>=0 and prev//9==j//9 and prev//3>=j//3:continue
        yield from words(n-1,j,step(x,j),s+chr(97+j))

def test():
    # Use the solved orbit so that short examples reach it.
    goal=tuple(sorted(base))
    deny={s.split()[0] for s in (ROOT/'data/six.txt').read_text().splitlines() if len(s.split()[0])<=5}
    def violation(s):
        return any(s[i:j] in deny for j in range(2,len(s)+1) for i in range(j-1))
    def axis(c):return (ord(c)-97)//9
    # The real rules have minimum length 3. Include three two-letter
    # patterns to force a nonempty intersection at depth five.
    deny.update(('aj','js','sa'))
    prefixes=Counter()
    for s,x in words(2):
        if len(s)==2:prefixes[x,axis(s[-1])]+=1
    suffix=Counter();bad=Counter()
    for s,x in words(3):
        # Reverse a syllable by inverting angles; its cuts commute.
        for a in range(3):
            if s and axis(s[0])==a:continue
            y=goal
            for c in reversed(s):
                j=ord(c)-97
                y=step(y,3*(j//3)+2-j%3)
            suffix[y,a]+=1
            if violation(s):bad[y,a]+=1
    cells={}
    for key,f in prefixes.items():
        v=suffix[key];b=bad[key]
        if not b:continue
        cells[len(cells),BASE*b//v]=(1,b,b*f,v*f)
    count=early=late=both=union=all_bad=0
    for s,x in words(5):
        count+=1
        if x!=goal:continue
        seam=len(s)>=2 and (len(s)==2 or axis(s[1])!=axis(s[2]))
        a=seam and violation(s[:2])
        b=seam and violation(s[2:])
        early+=a;late+=b;both+=a and b;union+=a or b;all_bad+=violation(s)
    assert count==sum(A[:6]) and 0<both<min(early,late)
    assert sum(b for _,_,b,v in cells.values())==late
    assert union==early+late-both<=all_bad
    for gain,p,low,high in envelope(cells,early):
        assert gain+BASE*early<=union*BASE
        assert gain+p*early==sum(min(BASE*b,p*v) for _,_,b,v in cells.values())
    print('Checked',count,'words and all',BASE+1,'weights. Intersection',both,'union',union)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    test()
