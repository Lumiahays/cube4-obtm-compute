"""Build fixed integer scores without reading any of the bridge samples."""
from spectrum import A,geometry,kernel,residual
from test_extensions import target_orbit
from fractions import Fraction as Q

def prepare():
    for mode,dim in [('W',23),('CC',252),('WW',252),('CW',529)]:
        pts,types,moves,dims=geometry(mode)
        d,T,labels,size=next(kernel(types,moves,[35]))
        print(mode,len(labels),len(pts))
        for j,col in enumerate(zip(*T)):
            v,q=residual(mode,pts,dims,col)
            print(*(round(Q(x*dim*1000000,q*size[j]*sum(A))) for x in v))
    for s in sorted(target_orbit()):print(*s)
if __name__=='__main__':prepare()
