from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from math import comb
import json,sys
if not __debug__: raise RuntimeError('Assertions required')
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'center'))
import powerC
count=0
for path in sorted((base/'middle').glob('*.json')):
 t=json.loads(path.read_bytes())
 E=path.name[0]=='E'
 if E:
  for k in ('left','right'):
   assert t[k][74]>=0
   del t[k][74]
 lo,hi,left,right,W,l,M,cuts,ticks=powerC.prepare(t)
 d,PC,ZC=powerC.time_controls(lo,hi,left,right,W,l,M,cuts,ticks)
 for k in range(9):
  u=F(k,8); a=(1-u)*lo+u*hi
  p=[(1-u)*x+u*y for x,y in zip(left,right)]
  def col(i):return sum(F(comb(8,j)*k**j*(8-k)**(8-j),8**8*d)*row[i] for j,row in enumerate(PC))
  r=a*a; s=1-r
  assert col(40)==((1+a)**9+(1-a)**9)/4
  assert col(47)==s*p[32]
  assert col(32)==p[32] and col(23)==p[23]
  assert col(41)==p[35]-a*s*p[34]-s*r**2*p[37]+sum(p[i]*(2*q-3*q*q*(3*l-2*M*M)) for i,q in enumerate(ticks,38))
  assert col(42)==-a**3*p[34]-2*sum(p[i]*q for i,q in enumerate(ticks,38))
  for i in range(4):assert col(i-24)==p[i+62]
  for i in range(16):assert col(i-17)==p[i+53 if i<9 else i+37]
  assert col(-1)==p[46]*r+p[47]*a+p[48]*s*r+p[50]*a**3+p[51]*s*a**3
  h=sum((-1)**(j+1)*p[j] for j in range(66,74))
  assert col(-20)==h and col(-19)==h*r**2 and col(-18)==h*(3*(l+W)-4*M*M)*r*s
  for j,c in enumerate(cuts):
   assert col(48+2*j)==p[74+j]/(1-abs(c))**2
   assert col(49+2*j)==s*col(48+2*j)
  count+=1
print('PASS',count)
