from pathlib import Path
import sys,json
from fractions import Fraction as Q
from math import ceil
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent.parent/'nearjoint'))
import verify9 as V
import verify40 as S
AT=V.AT
WT=V.WT
def cost(w,d0,d):return V.cost(w,d0,d)+((Q(3,8)-V.A)*d+Q(1,32))*(w[11]+w[42])
def budget(w,d0,lo,hi):
 b,c,e=[cost(w,d0,z) for z in (lo,(lo+hi)/2,hi)]
 return -ceil(max(b,e,2*c-(b+e)/2))
def basic(row):
 L,D,x,y,h,w,v=row
 assert all(type(z) is int for z in [L,D,x,y,h,*w,*v])
 assert 250<=L<D<=300 and 8000<=x<y<=9450 and 250<=h<=300
 w=tuple(w);v=tuple(v);a=Q(x,AT);d=Q(h,1000)
 for z in (w,v):
  assert len(z)==71 and z[66]==0
  for i in [0,31]:
   assert min(z[i+11:i+31])>=0 and z[i+12]>=10**6
  assert budget(z,d,Q(L,1000),Q(D,1000))*128*((1+a)/2)**9>=WT//1000
 assert V.spec(x,y,w,v)[0]==0
 ok,ct=V.spatial(x,y,w,v,d)
 assert ok,(L,D,x,y,h)
 return ct
def cover(rows,lo=250,hi=300,start=8000,end=9450):
 ds=sorted(set([lo,hi]+[z for row in rows for z in row[:2]if lo<z<hi]))
 for l,h in zip(ds,ds[1:]):
  t=start
  for x,y in sorted((row[2],row[3]) for row in rows if row[0]<=l and h<=row[1]):
   if x<=t:t=max(t,y)
  assert t>=end,(l,h,t)

def check(row):
 if len(row)==7:return basic(row)
 l,h,x,y,g,L,U,mode,w,v=row
 assert 250<=l<h<=300 and 8000<=x<y<=9450 and 250<=g<=300
 assert L==0 and U==750 and mode==0 and w[66]==v[66]==0
 return S.check(row)
if __name__=="__main__":
 if not __debug__:raise RuntimeError('Assertions required')
 rows=json.loads((home/'Whole.json').read_text())
 cover(rows)
 total=0
 for row in rows:
  c=check(row);total+=c
  print(*row[:5],len(row[-1]),c,flush=True)
 print('PASS',len(rows),'boxes',total,'spatial leaves')

