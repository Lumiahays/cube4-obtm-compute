from collections import Counter
import sys
from itertools import permutations,product
from heapq import heappop,heappush
coords=list(product((-3,-1,1,3),repeat=3))
K=[(v,a) for v in coords if sum(abs(x)==3 for x in v)==3 for a in range(3)]
W=[v for v in coords if sum(abs(x)==3 for x in v)==2]
C=[v for v in coords if sum(abs(x)==3 for x in v)==1]
def transform(v,h):return tuple(v[h.index(i)] for i in range(3))
hs=list(permutations(range(3)))
cg=[[C.index(transform(v,h)) for v in C]for h in hs]
wg=[[W.index(transform(v,h)) for v in W]for h in hs]
kg=[[K.index((transform(v,h),h[a])) for v,a in K]for h in hs]
col=[2*next(a for a,x in enumerate(v)if abs(x)==3)+int(3 in v) for v in C]
g=hs.index((1,2,0))
partner=[W.index(tuple(-x if abs(x)==1 else x for x in v))for v in W]
gorb=[min(i,wg[g][i],wg[g][wg[g][i]])for i in range(24)]
def test(p):
 wing=[x-24 for x in p[24:48]]
 if any(gorb[partner[wing[i]]]==gorb[wing[partner[i]]]for i in range(24)):return
 assert all(p[x]==kg[h][p[i]]for h in range(6) for i,x in enumerate(kg[h]))
 assert all(wing[x]==wg[h][wing[i]]for h in range(6)for i,x in enumerate(wg[h]))
 a=[0]*24
 for i,j in enumerate(p[48:]):a[j-48]=col[i]
 # color action induced by h
 for h in range(6):
  for i in range(24):
   if a[cg[h][i]]!=2*hs[h][a[i]//2]+a[i]%2:return
 return bytes(p[:48])+bytes(a)

# independent 72-slot geometric replay
slots=K+[(v,-1)for v in W+C]
maps=[]
for m in range(27):
 a=m//9;b=(a+1)%3;c=(a+2)%3;maps.append([])
 for v,i in slots:
  v=list(v)
  if v[a]>=3-2*(m//3%3):
   for _ in range(m%3+1):
    v[b],v[c]=-v[c],v[b]
    if i==b:i=c
    elif i==c:i=b
  maps[-1].append(slots.index((tuple(v),i)))
I=bytes(range(72));tail=bytes(range(72,256))
rows=[]
for line in open(sys.argv[1]):
 n,w,c,p=line.split();n=int(n);p=bytes(map(int,p.strip(',').split(',')))
 q=I
 for m in w:q=q.translate(bytes(maps[ord(m)-97])+tail)
 assert q==p
 assert all(p[x]==kg[h][p[i]]for h in range(6) for i,x in enumerate(kg[h]))
 assert all(p[24+x]-24==wg[h][p[24+i]-24]for h in range(6)for i,x in enumerate(wg[h]))
 rows.append((n,(ord(w[0])-97)//3,(ord(w[-1])-97)//3,p+tail,w))
assert len(set(w for *_,w in rows))==60
print('INDEPENDENT_REPLAY',len(rows))
layers=[Counter() for _ in range(36)];layers[0][I,9]=1
cross_total=0;target_set=set()
for d in range(36):
 z=layers[d]
 if not z:continue
 hits=Counter();cache={}
 for (p,l),count in z.items():
  if p not in cache:cache[p]=test(p)
  v=cache[p]
  if v is not None:hits[v]+=count
  for n,f,g,q,w in rows:
   if d+n<=35 and (l//3!=f//3 or l<f):layers[d+n][p.translate(q),g]+=count
 hit_count=sum(hits.values());cross_total+=hit_count;target_set.update(hits)
 print('DEPTH',d,'states',len(cache),'weighted_returns',sum(z.values()),'visible_cross_words',hit_count,'visible_cross_states',len(hits),flush=True)
print('TOTAL_CROSS_WORDS',cross_total,'ORBIT_ANCHORED',cross_total//6,'TARGET_STATES',len(target_set))
assert cross_total%6==0

