"""Additional stationary boxes, unshifted first 71 rows use the definitions of verify55.py."""
from fractions import Fraction as Q
from math import comb,ceil
from pathlib import Path
import json
import verify55 as core
WT=core.WT
AT=core.AT
CAP=Q(44,100)
PS=[Q(i,1000) for i in (125,150,175,200,225,250,275,300)]

def spec(x,y,w,v):
 # Only here substitute gamma_7 - gamma_15. In the spatial part keep gamma_7.
 def shifted(z):return z[:78]+(z[78]-z[86],)+z[79:]
 oldcap,oldps=core.CAP,core.PS
 core.CAP,core.PS=CAP,PS
 try:
  return core.spec(x,y,shifted(w),shifted(v))
 finally:
  core.CAP,core.PS=oldcap,oldps
  core.spec.cache_clear()

def space(x,y,w,v,d):
 # All c-dependent spatial rows are scalar multiples of the same polynomial.
 def short(z):
  a=sum(c*h for c,h in zip(PS,z[88:]))/core.PS[0]
  return z[:88]+(a,0,0,0)
 return core.spatial(x,y,short(w),short(v),d)

def margin(w,v,x,y,d,l,h):
 # Price in degree (3,3), maximizing pointwise over W in [0,.69-(1-2D)^2].
 R=core.mul([x,y],[x,y])
 slope=core.mul([AT*AT-R[0],2*AT*AT-R[1],AT*AT-R[2]],[u[79]+u[80] for u in (w,v)])
 sub=core.mul([AT*AT,2*AT*AT,AT*AT],[2*(u[81]+u[82]) for u in (w,v)])
 vals=[]
 for i in range(4):
  def price(r):return ((3-i)*core.cost(w,d,r)+i*core.cost(v,d,r))/3
  A=price(l);C=price(h);B=2*price((l+h)/2)-(A+C)/2
  L=core.mul([1,1],[A,2*B,C])
  s=Q(slope[i]-sub[i],comb(3,i)*AT*AT)
  f=Q((3-i)*w[86]+i*v[86],3)
  cap=[Q(69,100)*j-z for j,z in zip((1,2,1),core.mul([1-2*l,1-2*h],[1-2*l,1-2*h]))]
  Z=core.mul([f+s*(l-d),f+s*(h-d)],cap)
  vals.extend((a+max(0,b))/comb(3,j) for j,(a,b) in enumerate(zip(L,Z)))
 return -ceil(max(vals))

def check(row):
 l,h,x,y,g,w,v=row
 assert all(type(i) is int for i in [l,h,x,y,g,*w,*v])
 assert 225<=l<h<=250 and 225<=g<=250 and 4200<=x<y<=8000
 d=Q(g,1000);w=tuple(w);v=tuple(v)
 for z in (w,v):
  assert len(z)==96 and z[85]==z[87]==0 and min(z[88:])>=0 and max(map(abs,z))<=200*WT
  for i in [0,31]:assert min(z[i+11:i+31])>=0 and z[i+12]>=10**6
 assert margin(w,v,x,y,d,Q(l,1000),Q(h,1000))*128*((1+Q(x,AT))/2)**9 >= WT//1000
 assert spec(x,y,w,v)[0]==0
 ok,ct=space(x,y,w,v,d)
 assert ok,(l,h,x,y,g)
 return ct
def cover(rows):
 ds=sorted(set([225,250]+[i for row in rows for i in row[:2]]))
 for l,h in zip(ds,ds[1:]):
  a=4200
  for x,y in sorted((row[2],row[3]) for row in rows if row[0]<=l and h<=row[1]):
   if x<=a:a=max(a,y)
  assert a==8000,(l,h,a)
if __name__=='__main__':
 if not __debug__:raise RuntimeError("Assertions required")
 rows=json.loads(Path(__file__).with_name('table50.json').read_text())
 cover(rows)
 count=0
 for row in rows:
  ct=check(row);count+=ct
  print(*row[:5],ct,flush=True)
 print('PASS',len(rows),'boxes',count,'spatial leaves')
