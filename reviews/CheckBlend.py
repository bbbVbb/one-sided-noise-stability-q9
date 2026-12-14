from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from math import comb
import json,sys
if not __debug__: raise RuntimeError('Assertions required')
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'nearjoint'))
import verify9,verify55
T=10000; scale=10**9
# Independent exact polynomial for whole two-posterior numerator:
# (1-u)^j (1+u)^(9-j) + (1+u)^j (1-u)^(9-j).
def B(j):
 return [2*comb(9,j)*sum((-1)**r*comb(j,r)*comb(9-j,k-r) for r in range(k+1)) if k%2==0 else 0 for k in range(9)]
@lru_cache(None)
def controls(x,y,N):
 # Unnormalized homogeneous Bernstein coefficient for u^i*(1-u^2) at degree N.
 def power(i,k):
  return sum(comb(i,j)*comb(N-i,k-j)*x**(i-j)*y**j*T**(N-i) for j in range(min(i,k)+1))
 pc=[[power(i,k)-power(i+2,k) for k in range(N+1)] for i in range(9)]
 def col(j,d):
  return [sum(c*(i if d else 1)*pc[i][k] for i,c in enumerate(B(j))) for k in range(N+1)]
 return [[col(j,d) for j in range(10)] for d in (0,1)]
n=0;count=0
for f in ('nearjoint/table9','nearjoint/table55','nearjoint/table50','nearjoint/table40','rev9/m30/table30','dual/Table30High','rev9/band40/Whole','rev9/Band'):
 for row in json.loads((base/(f+'.json')).read_bytes()):
  n+=1
  x,y=row[2:4];w,v=row[-2:]; a=verify9 if len(w)==71 else verify55
  z=a.blend(x,y,w,v);N=len(z)-1
  bi,db=controls(x,y,N-1)
  for k,(C,U,V,q,*_) in enumerate(z):
   def affine(c,h=scale,t=scale):
    return (h*c[k] if k<N else 0)+(t*c[k-1] if k else 0)
   def lam(c):return affine(c,w[66],v[66])
   den=9*affine(bi[0])
   assert den>0 and q*den==den-lam(db[0])
   for j in range(10):
    assert den*C[j]==9*(lam(bi[j])-affine(bi[j]))+lam(db[j])
    if j<9:
     assert den*U[j]==(j+1)*lam(bi[j+1])
     assert den*V[j]==-(9-j)*lam(bi[j])
   count+=29
 print(f,n,count,flush=True)
print('PASS',n,count)
