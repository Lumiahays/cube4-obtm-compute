"""Evaluate signed suffix bounds with symmetry and per-branch expansion."""
from fractions import Fraction
from forest import Forest, M, N, ORBIT, P, lines, scale

def read_graph():
    def edges(s):
        return tuple(tuple(map(int,t.split(':'))) for t in s)
    nodes=[]
    groups={i:[] for i in range(3,7)}
    for row in lines('paired.txt'):
        kind,*args=row.split()
        if kind=='node':
            j,n=map(int,args[:2])
            kids=edges(args[2:])
            assert j==len(nodes)+8 and 3<=n<=6 and kids
            assert all(0<v<j and c>0 for v,c in kids)
            lengths=[(v if v<8 else nodes[v-8][0],c) for v,c in kids]
            assert all(n<i<=min(7,n+3) for i,_ in lengths)
            for s in (1,2,3):
                assert sum(c for i,c in lengths if i==n+s)<=P[s]
            nodes.append((n,kids))
        elif kind=='use':
            r=int(args[0])
            drop=tuple(map(int,args[2:5]))
            use=edges(args[5:])
            assert all(8<=v<len(nodes)+8 and c>0 for v,c in use)
            groups[r].append((drop,use))
        else:assert kind in ('boundary','pair')
    assert all(len(g)==2 for g in groups.values())
    return nodes,groups

class Adaptive(Forest):
    def __init__(self):
        super().__init__()
        self.nodes,self.groups=read_graph()

    def reductions(self,k,top,gap):
        # Expand only along marked paths. An unmatched negative leaf
        # becomes exactly cancellable if its parent has been expanded.
        cost=[0]*3+[sum(P[j]*top[i+j] for j in range(1,min(k-i,3)+1))-top[i]
                    for i in range(3,7)]
        value=gap[:8]
        for i,kids in self.nodes:
            saving=-cost[i]
            for v,c in kids:saving+=c*value[v]
            value.append(max(0,saving))
        result={}
        for r,g in self.groups.items():
            best=0
            for drop,roots in g:
                gain=drop[0]*gap[5]+drop[1]*gap[6]+drop[2]*gap[7]
                for v,c in roots:gain+=value[v]*c
                best=max(best,gain)
            result[r]=best
        return result

    def cap(self,k,m):
        if k<8 or not m:return super().cap(k,m)
        top=[0]*3+[self.fw[k-i].top(m) for i in range(3,k+1)]
        low=[0]*3+[self.fw[k-i].total-self.fw[k-i].top(M-m) for i in range(3,k+1)]
        gain=self.reductions(k,top,[x-y for x,y in zip(top,low)])
        best=6*self.h[k]
        debt=0
        for r in range(k,2,-1):
            row=self.boundaries[k][r-3]
            value=sum(x*top[i] for i,x in row)-debt-gain.get(r,0)
            best=min(best,value)
            debt+=self.dead[r]*low[r]
        assert best*M>=m*6*self.h[k]
        return best

def compute():
    current=Adaptive()
    old=Forest()
    bw=[list(map(int,row.split())) for row in lines('backward.txt')[1:]]
    dots={(int(d),int(k)):6*int(dot)*scale(int(d)-int(k))
          for _,d,k,probe,dot in (s.split() for s in lines('coupled.txt')[5:])}
    reference={int(t[1]):int(t[3]) for row in lines('forest.txt')
               if (t:=row.split())[0]=='radius'}
    e=q=r=0
    for d in range(1,36):
        g=2*e+int(scale(d-1)>1)
        delta=scale(d)-scale(d-1)
        e,q,r=q+9*g+delta,r+27*g+delta,27*g+delta
        if d<34:continue
        raw=bw[d-1][-1]*scale(d)+3*e
        previous=gain=0
        for k in range(3,d+1):
            uniform=6*old.h[k]*bw[d-k-1][2]*scale(d-k) if d>k else 0
            before=max(old.deduction(d,k),uniform,dots.get((d,k),0))
            after=max(current.deduction(d,k),uniform,dots.get((d,k),0))
            assert after>=before
            if after>before:print('gain',d,k,after-before)
            previous+=before
            gain+=after-before
        assert previous==reference[d] and gain>0
        ratio=Fraction((6*raw-previous-gain)*M,6*ORBIT*N)
        print('radius',d,'deduction',previous+gain,'gain',gain)
        print('ratio',ratio,float(ratio))
        assert 0<ratio<Fraction({34:'0.076597325',35:'1.63272256'}[d])
        if d==34:print('conditional tail',float(1-ratio))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    compute()
