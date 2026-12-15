from collections import defaultdict
from pathlib import Path
import suffix_model as s
from time import monotonic
T=monotonic()
seen={(a,s.J):() for a in s.GOALS}
q=seen.copy()
for _ in range(3):
 layer={}
 for (x,h),w in q.items():
  for m in s.MOVES:
   u=s.step(x,m),s.half(s.fast(s.TE[m],h))
   if u not in seen: layer.setdefault(u,(s.inverse(m),)+w)
 seen.update(layer);q=layer
by=defaultdict(list)
for (x,h),w in seen.items():by[x].append((h,w))
for start,code in s.GOALS.items():
 hits={}
 stack=[(start,())]
 while stack:
  x,pre=stack.pop()
  inv=s.backward(pre)
  for h,post in by[x]:
   for m in inv:h=s.fast(s.TE[m],h)
   hits.setdefault(s.half(h),pre+post)
  if len(pre)<3:stack.extend((s.step(x,m),pre+(m,)) for m in s.MOVES)
 claimed={int(l,16) for l in Path(f'masks/good_masks_code{code}.txt').read_text().splitlines() if l and not l.startswith('#')}
 assert set(hits)==claimed,(code,len(hits),len(claimed))
 for h,w in hits.items():
  x=start
  assert len(w)<=6
  for m in w:x=s.step(x,m);h=s.fast(s.TE[m],h)
  assert x in s.GOALS and s.half(h)==s.J
 print('code',code,'verified suffix masks',len(hits),'time',round(monotonic()-T,3),flush=True)
