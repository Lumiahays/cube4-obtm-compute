from pathlib import Path
s=Path("short_return_weighted.py").read_text();exec(s[:s.index("rows=[]")])
from collections import Counter
maps=[bytes(p)+tail for p in maps]
def orbs(M):
 O=[]
 for i in range(len(M[0])):
  if not any(i in a for a in O):O.append(tuple(sorted(set(m[i]for m in M))))
 return O
R=[o for o in orbs(wg) if len(o)==6]
K1=bytes([0,1,2,19,18,20,17,16,15,12,14,13,9,11,10,8,7,6,4,3,5,21,22,23])
def sign(p):return sum(p[i]>p[j]for i in range(len(p))for j in range(i+1,len(p)))%2
def eta(p):
 for h in (1,2):
  assert all(p[x]==kg[h][p[i]]for i,x in enumerate(kg[h]))
  assert all(p[24+x]-24==wg[h][p[24+i]-24]for i,x in enumerate(wg[h]))
 k=p[:24];assert k in (I[:24],K1)
 w=bytes(x-24 for x in p[24:48]);sg=sign(w);sw=w[R[0][0]] not in R[0]
 return (sg^sw)|((sg^(k==K1))<<1)
def norm(w):return all(a//9!=b//9 or a//3<b//3 for a,b in zip(w,w[1:]))
def conj(w,h):
 odd=sign(h)
 return tuple(9*h[m//9]+3*(m//3%3)+(2-m%3 if odd else m%3)for m in w)
def replay(w):
 p=I
 for m in w:p=p.translate(maps[m])
 return p
raw={};rep=Counter();effects={};vis=Counter()
for line in open("odd13-reps.tsv"):
 if not line.strip() or line.startswith('mid '):continue
 m,e,w=line.split();m,e=int(m),int(e);w=tuple(ord(c)-97 for c in w);assert norm(w) and len(w)==13 and w[6]==m
 assert eta(replay(w))==e;rep[m,e]+=1
 for h in hs:
  u=conj(w,h);assert norm(u)
  if u in raw:assert raw[u]==e;continue
  p=replay(u);assert eta(p)==e
  raw[u]=e
  txt=''.join(chr(i+97)for i in u)
  effects[p]=min(effects.get(p,txt),txt)
  if test(p) is not None:vis[e]+=1
print("REPS",sorted(rep.items()))
print("ALL_WORDS",sorted(Counter(raw.values()).items()),"ALL_EFFECTS",len(effects),"VISIBLE_CROSS_WORDS",dict(vis))
hist=Counter(eta(p)for p in effects);print("EFFECT_HIST",sorted(hist.items()))
# Since all shorter returns lie in eta=0 subgroup, every nonzero 13-word is a first return:
# a split into smaller returns would have eta0 by the homomorphism.
with open("odd13-effects.tsv","w")as o:
 for p,w in sorted(effects.items()):o.write(f"13 {w} {eta(p)} "+','.join(map(str,p))+",\n")

