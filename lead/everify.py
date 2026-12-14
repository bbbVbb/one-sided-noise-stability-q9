from ecbuild import *
from fractions import Fraction as F
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from center.powerC import audit as audit0,Unresolved
def spatial(t):
 z=dict(t)
 for i in ['left','right']:
  assert t[i][74]>=0
  z[i]=t[i][:74]+t[i][75:]
 return z
def audit(t,*a,**kw):return audit0(spatial(t),*a,**kw)
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'red'))
from spectrum.powerE import upper
def pad(t,D):
  t=t.copy()
  if t['dim']==D:return t
  n=75+len(t['cuts'])
  z=t['dim']
  assert z<D and t['lo']==t['hi']
  a=t['lo']/1e4; s=1-a*a
  p=t['left'].copy()
  e=z+z%2;o=z+1-z%2
  p[-5]=round(.5*((p[46]+(e-1)*s*p[48])*a**e+(p[47]+(o-1)*s*p[49])*a**o+(p[50]+s*((e-1)*p[51]+(o-1)*p[52]))*a**(e+o)))
  p[-2:]=[0,0];tmp=p[-4];p[-4]=0;p.extend([0]*(5*(D-z)));p[n+2+5*z+2]=tmp
  t.update(left=p,right=p,dim=D)
  return t
def segment(l,r):
  D=max(l['dim'],r['dim'])
  t=pad(l,D);v=pad(r,D)
  t.update(right=v['right'],hi=v['hi'])
  return t
def restrict(t,l,h):
  a,b=t['lo'],t['hi']
  if l==a and h==b:return t
  def pv(u):
    return [((b-u)*x+(u-a)*y+(b-a)//2)//(b-a) for x,y in zip(t['left'],t['right'])]
  return dict(t,lo=l,hi=h,left=pv(l),right=pv(h))
def test(t,eps=F(1,1000),subs=0):
  fee=upper(t)
  return fee,audit(t,eps+fee,subs)


