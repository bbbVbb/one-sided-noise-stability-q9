from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from itertools import pairwise
import json,sys,hashlib
if not __debug__: raise RuntimeError('Assertions required')
base=Path(__file__).resolve().parents[1]
boxes=[]
keys=['lo','hi','ml','mh','wl','wh']
def addrow(a,b,m,n,w,v):boxes.append((a,b,m,n,w,v))
log=(base/'logs/isolated.log').read_text()
seen=Counter()
for f in ('middle','outskirts/tables','lead/skytables','high/joint/tables4400','high/joint/tables5200'):
 for path in (base/f).glob('*.json'):
  t=json.loads(path.read_bytes()); a,b,m,n,w,v=[t[k] for k in keys]
  assert a<b and m<n and w<v
  assert path.name+' '+hashlib.sha256(path.read_bytes()).hexdigest() in log
  if f=='middle':
   e=path.name.startswith('E')
   seen['E' if e else 'D']+=1
   assert m==0 and n==3000 and 5200<=w<v<=6770
   for j in ('left','right'):
    P=t[j]
    if e:assert P[74]>=0
    W=F(v,10000); M=F(n,10000)
    assert 0<=P[35] and 0<=P[23] and 256*W**5*P[35]**2<=F(797885,1000000)**2*P[23]**2*(2*W+M*M)**2
    assert all(P[i]>=0 for i in (*range(20,32),*range(35,46),*range(66,74)))
    assert len(P)==74+e+len(t['cuts'])+2+5*t['dim']
  else:seen[f]+=1
  addrow(a,b,m,n,w,v)
print(seen)
assert sum(seen.values())==237
for f in ('nearjoint/table9','nearjoint/table55','nearjoint/table50','nearjoint/table40','rev9/m30/table30','dual/Table30High','rev9/band40/Whole','rev9/Band'):
 rs=json.loads((base/(f+'.json')).read_bytes())
 for r in rs:
  d0,d1,a,b=r[:4]
  m,n=10000-20*d1,10000-20*d0
  w,v=(10*r[5],10*r[6]) if len(r)==10 else (0,6900 if f=='nearjoint/table50' else 7500)
  assert a<b and m<n and w<v
  if a>=8000 and f in ('rev9/band40/Whole','rev9/Band'):assert r[-2][66]==r[-1][66]==0
  assert all(min(p[11:31])>=0 and min(p[42:62])>=0 for p in r[-2:])
  addrow(a,b,m,n,w,v)
 print(f,len(rs),min(r[0] for r in rs),max(r[1] for r in rs))
print('raw',len(boxes))
addrow(2500,9500,3900,6200,7000,7500)
addrow(3700,9500,4200,5500,6900,7500)
addrow(8500,9450,0,3000,5200,6770)
addrow(2800,3200,6400,7000,0,7500)
def axis(k,*more):return sorted({p for r in boxes for p in r[k:k+2]}.union(more))
num=0
for m,n in pairwise(axis(2,0,3000,3500,4000,6000,7000)):
 cap=6770 if n<=3000 else 6880 if n<=3500 else 7040 if n<=4000 else 7500
 for w,v in pairwise(axis(4,0,cap)):
  if w>=cap:break
  es=sorted((a,b) for a,b,x,y,c,d in boxes if x<=m and n<=y and c<=w and v<=d)
  end=2800
  for a,b in es:
   if a<=end:end=max(end,b)
  if end<(9900 if n<=6000 else 9300):raise ValueError((m,n,w,v,end))
  num+=1
print('all strips verified',num)

