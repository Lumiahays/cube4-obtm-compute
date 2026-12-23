"""Union of endpoint capacities, without a word-independence assumption."""
from masks import balls,capacity,M
from verify import ROOT,N
from fractions import Fraction

def compute():
    data=[list(map(int,line.split())) for line in
          (ROOT/'data/protected.txt').read_text().splitlines()]
    assert len(data)==72 and N%M==0
    counts=[row[1] for row in data[:36]]
    for i,row in enumerate(data):
        assert row[0]==i%36 and row[1]==counts[i%36]
        for t,v in enumerate(row[2:]):
            if i%36+t<=35: assert 0<=v<=counts[i%36+t]
    assert sum(counts[:35])==722138344728943873556341591031324323988123443
    assert sum(counts)==14915709675322358636693058916069490958701455900
    caps=[]
    for j,ball in enumerate(balls()):
        num=capacity(ball)
        print('capacity',j,len(ball),num)
        caps.append(num*(N//M))
    volume=[]
    for d in range(36):
        u=sum(counts[:d+1])
        options=[(u,-1,0,0)]
        for h in (0,1):
            for t in range(min(d,3-h)+1):
                trapped=sum(counts[:t])+sum(data[36*h+j][2+t] for j in range(d-t+1))
                assert trapped<=u
                options.append((u-trapped+caps[h+t],h,t,trapped))
        best,h,t,trapped=min(options)
        volume.append(best)
        if d>=33:
            print('d',d,'h',h,'t',t,'trapped',trapped,'bound',best,'ratio',best/N)
    p=1-Fraction(volume[34],N)
    mean=35-Fraction(sum(volume[:35]),N)
    print('distance >= 35',N-volume[34],float(p))
    print('mean lower bound',float(mean))
    return p,mean,Fraction(volume[35],N)
if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable assertions')
    p,mean,ratio=compute()
    assert p>Fraction('0.90339318')
    assert mean>Fraction('34.89846407')
    assert ratio<Fraction('1.99519018')
