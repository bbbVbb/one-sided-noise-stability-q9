"""Local-minimum transport of D9 - kappa D9' from one center. Exact rationals."""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'flip'))
from bridge import kappa,curvature,magnitudes,rootupper
if not __debug__: raise RuntimeError("Do not use -O.")
def norm_bound(l,u,wl,wh,L,H):
    # h'' - L h' + H h is diagonal on Walsh levels k >= 1.
    def err(k):
        x,y=sorted((l**(k-2),u**(k-2)))
        A=k*(k-1)-L*k*u+H*l*l
        B=k*(k-1)-L*k*l+H*u*u
        return y*max(abs(A),abs(B))
    assert 0<l<=u<1 and L>=0 and H>=0 and 0<=wl<=wh<=1
    n=64
    while (n+1)**2*u>n*n:n+=1
    # Majorize k(k-1) by k^2 for the geometric tail.
    tail=u**(n-2)*(n*n+L*n*u+H*u*u)
    m2=max([tail]+[err(k) for k in range(2,n)])**2
    return max(w*err(1)**2+(1-w)*m2 for w in (wl,wh))
def ode(l,u,wl,wh,L,H,c,t):
    # D'' - p D' + q D <= R
    L,H,c,t=map(F,(L,H,c,t))
    assert t>0 and c>=0
    Z=norm_bound(l,u,wl,wh,L,H)
    p=16*c+L
    q=72*c*c+F(9,2)*H+432/t
    B=((1+u)**9+(1-u)**9)/4
    B1=9*((1+l)**8-(1-l)**8)/4
    B2=18*((1+u)**7+(1-u)**7)
    R=B2-p*B1+q*B+F(9,4)*(t*Z+1024/t)
    return p,q,max(0,R)
def right(a,ah,wl,wh,K):
    d=ah-a
    if not d:return F(0)
    candidates=[('.0','0','.6','15'),('5.75','6.6','.595','40'),('6.4','5.35','.57','24'),('4.25','1','.59','22'),('7.25','3.8','.555','17'),('6.4','8.9','.6','47')]
    opts=[curvature(a,ah,wl,wh)[0]]
    for c in candidates:
        p,q,R=ode(a,ah,wl,wh,*c)
        if p*d+q*d*d/2<1 and q*(d*d/2+K*d)<1:opts.append(R)
    return min(opts)*(d*d/2+K*d)
def third(u,wl,wh):
    x,y=magnitudes(u)
    k=3
    while u*(k+1)>k-2:k+=1
    z=k*(k-1)*(k-2)*u**(k-3)
    j=2
    while u*u*(j+1)**3>j**3:j+=1
    Q=j**3*u**(2*j-2)
    U=max(w+(1-w)*x*x for w in (wl,wh))
    G=max(w+(1-w)*Q for w in (wl,wh))
    return (126*((1+u)**6-(1-u)**6)+252*64*2*rootupper(U*G/(1-u*u))
            +108*128*y*rootupper(U*(1-wl))+576*z*rootupper(1-wl))
def left(a,al,wl,wh,K,minimum):
    d=a-al
    if not d:return F(0)
    B,C=curvature(al,a,wl,wh)
    t=max(F(0),d-K)
    cost=C*(K**2-max(F(0),K-d)**2)/2
    if minimum:
        M=third(a,wl,wh)
        cost=min(cost,M*(d**3/3-(d-K)*d*d/2+t**3/6))
    return B*t*t/2+cost
@lru_cache(1024)
def loss(a,al,ah,wl,wh,K,minimum=True):
    a,al,ah,wl,wh,K=map(F,(a,al,ah,wl,wh,K))
    assert 0<al<=a<=ah<1 and 0<=wl<=wh<=1 and K>=0
    return max(left(a,al,wl,wh,K,minimum),right(a,ah,wl,wh,K))

