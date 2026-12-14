from fractions import Fraction as Q
from functools import lru_cache
from math import comb,ceil,floor,lcm,isqrt
from pathlib import Path
import json
A=Q(1,2)
CAP=Q(4475,10000)
PS=[Q(i,100) for i in (15,20,25,30)]
WT=10**9
AT=10000
SS=10**15
def cost(w,d0,d):
 s=0
 for h in [0,31]:
  v=w[h:h+31]
  s+=v[0]+(v[1]+v[2]+A*v[11]+v[13]*Q(1,2))*d+(v[3]+v[4]+v[14])*d*d+(v[5]+(v[6]+v[7])*d)*(d0-d)+v[12]*(d0-d)**2+v[10]*d*(1-d)
 return s+d*d*(w[63]+2*w[64]+w[65])+2*(d0-d)*d*(w[68]+w[69])
def budget(w,d0,lo,hi):
 s,t,r=[cost(w,d0,d) for d in [lo,(lo+hi)/2,hi]]
 return -ceil(max(s,r,2*t-(s+r)/2))
def cr(ss):
 a,b,c=ss
 # Returns integer needed to add to diagonal of [[a,c/2],[c/2,b]]
 return (isqrt((a-b)**2+c*c)+2-a-b)//2
@lru_cache(128)
def spec(x,y,w,v):
 # x,y scaled by AT; w,v scaled by WT
 assert 0<x<=y<AT and max(map(abs,w+v))<=200*WT
 j=50
 while y*(j+1)**2>AT*j*j or (20*200*WT*j*j*y**(j-2)*100>AT**(j-2)) or (200*WT*82**j*100>100**j):
  j+=5
 K=j
 # degree 4 Taylor, tail bounded by theta^5
 z=5;n=z+1
 B=[comb(n,i) for i in range(n+1)]
 L=lcm(*B,*[comb(z,i) for i in range(z+1)])
 @lru_cache(None)
 def power(h):
  den=AT**h
  ts=[comb(h,i)*(y-x)**i*x**(h-i) if i<=h else 0 for i in range(z)]
  ub=ts+[y**h-sum(ts)];lb=ts+[0]
  return tuple((sum(lb[i]*comb(k,i)*L//comb(z,i) for i in range(k+1))*SS//(den*L),
          -(-sum(ub[i]*comb(k,i)*L//comb(z,i) for i in range(k+1))*SS//(den*L))) for k in range(z+1))
 def vals(j):
  q=j-1
  def mats(g):
   mats=[(g[h+10]+(j==1)*g[h+11]+(j%2)*g[h+13],g[h+14],-g[h+3]-q*g[h+6],-g[h+4]-q*g[h+7]-q*q*g[h+12]-j*g[h+8],0) for h in [0,31]]+[(g[65],0,2*(g[64]+q*g[69]),g[63]+2*q*g[68],0)]
   if j in [1,3]:
    h=g[71:]
    # Rounded outward on the W coefficient via Cauchy 1st level
    W=h[7]+ceil(sum(6*c*c*CAP**2*k for c,k in zip(PS,h[17:]))) if j==1 else sum(h[17:])
    kj,bj,uk,ub=(h[1],h[2],h[3],h[4]) if j==1 else (0,0,0,0)
    # Replace exact common weight by upper bound simultaneously in both diagonals and cross
    delta=[(-W-kj,0,-uk,0,0),(-W+bj,0,ub,0,0),(-2*W-kj+bj,0,-uk+ub,0,0)]
    mats=[tuple(a+b for a,b in zip(u,v)) for u,v in zip(mats,delta)]
   return mats
  J=-(-82)**j*SS;D=100**j
  mw= mats(w);mv=mats(v)
  O=((SS,SS),(J//D,-(-J//D)))
  P=power(j);U=power(2*j);V=power(2*j-2)
  def box(t):return O+(P[t],U[t],V[t])
  for i in range(n+1):
   b0=box(min(z,i));b1=box(max(0,i-1))
   def bound(h,sign=1):
    return sign*((n-i)*sum(c*bb[sign*c<0] for c,bb in zip(mw[h],b0))+i*sum(c*bb[sign*c<0] for c,bb in zip(mv[h],b1)))
   a=bound(0);b=bound(1);c=max(-bound(2),-bound(2,-1))
   yield cr((a,b,c))
 # full tail: |A_i-v10|+|c-v65|/2 <= 20*maxcoef*j^2 a^(j-2)+maxcoef*.82^j <= .02 raw units
 tail=max(cr((g[10],g[41],g[65])) for g in (w,v))+1
 value,j=max((max(vals(j)),j) for j in range(1,K))
 return max(tail,value//(SS*n)+1,0),j

import numpy as np
import time
N=14
W=2**19
H=2**24
Z=2**22
def mul(*polys):
 f=[1]
 for g in polys:
  v=[0]*(len(f)+len(g)-1)
  for i,x in enumerate(f):
   for j,y in enumerate(g):v[i+j]+=x*y
  f=v
 return f
def elev(*polys):
 return mul(*polys,*([[1,1]]*(N-sum(len(q)-1 for q in polys))))
def blend(x,y,w,v):
 # homogeneous Bernstein forms, omit binomial factors
 a=[x,y]; p=[AT-x,AT-y];q=[AT+x,AT+y]
 t=mul(p,q);r=mul(a,a)
 B=[]; DB=[]
 for j in range(10):
  R=[0]*10;D=[0]*10
  for k in [j,9-j]:
   prod=[p]*k+[q]*(9-k)
   R=[u+comb(9,j)*h for u,h in zip(R,mul(*prod))]
   for i in range(9):
    h=mul(a,*prod[:i],*prod[i+1:])
    D=[u+comb(9,j)*(-z if i<k else z) for u,z in zip(D,h)]
  B.append(R);DB.append(D)
 # degree 9 reduced to degree 8 since even symmetric
 def red(R):
  b=[R[0]]
  for u in R[1:9]:b.append(u-b[-1])
  assert b[-1]==R[-1]
  return b
 B=list(map(red,B));DB=list(map(red,DB))
 ts=[w[66],v[66]]
 unit=[[1,0],[0,1]]
 T=elev(t,B[0])
 blendw=[elev(t,B[0],i) for i in unit]
 blendg=[elev(r,B[0],i,j) for i in unit for j in unit]
 GB=[elev(t,ts,h) for h in B]
 GB1=[elev(t,ts,h) for h in DB]
 TT=[elev(t,h) for h in B]
 out=[]
 for i in range(N+1):
  d=9*WT*T[i]
  F=[Q(9*GB[j][i]+GB1[j][i]-9*WT*TT[j][i],d) for j in range(10)]
  K=[Q((j+1)*GB[j+1][i],d) for j in range(9)]
  L=[Q(-(9-j)*GB[j][i],d) for j in range(9)]
  const=1-Q(GB1[0][i],d)
  u=[Q(c[i],T[i]) for c in blendw]
  g=[Q(c[i],T[i]) for c in blendg]
  assert sum(u)==1 and min(g+u)>=0
  out.append([F,K,L,const,u,g])
 return out

grid=[[8,11,14,18,22,35,50,60,67,73,79,84,89,93,96,98],[3,7,10,13,17,20,26,31,36,48,54,61,65,72,86,92]]
@lru_cache(None)
def loglo(z):
 assert 1<=z<10**10
 e=0
 while z>2:z/=2;e+=1
 u=(z-1)/(z+1)
 return Q(floor(10**14*2*sum((u**i+e*Q(1,3)**i)/i for i in range(1,32,2))),10**14)
def arr(A):return np.array(A,dtype=np.int64)
def mx(A):return max(-int(A.min()),int(A.max()))
def safe(A,limit):assert mx(A)<limit,(mx(A),limit)
@lru_cache(5000)
def powers(l,h):
 D=lcm(l.denominator,h.denominator)
 x=int(l*D);y=int(h*D)
 J=252*D**9
 # comb(9,t) divides 252
 A=[[sum(comb(i,j)*comb(9-i,t-j)*y**j*x**(t-j) for j in range(t+1))*(252//comb(9,t))*D**(9-t) for i in range(10)] for t in range(10)]
 P=arr([[H*z//J for z in row] for row in A])
 return A,J,P
def peval(A,J,c):
 t=lcm(*(q.denominator for q in c)); ss=[int(q*t)*H for q in c]
 return [sum(z*e for z,e in zip(u,ss))//(J*t) for u in zip(*A[:len(c)])]
def dots(C,F):
 # C shape (parameter, k), coeffs floor at Z, nonnegative
 # F shape (k,...), entries floor at H
 safe(C,15*Z)
 assert C.min()>=0 and (mx(C)+1)*(mx(F)+1)*C.shape[1]<2**62
 P=C@F
 lo=(P+np.minimum(0,F).sum(axis=0))//(Z*(H//W))
 hi=-((-P-np.maximum(0,F+1).sum(axis=0)-C.sum(axis=1)[:,None])//(Z*(H//W)))
 return lo,hi
def caps(amin,amax,mid):
 u=min(mid,1-mid)
 C=[]
 for a in (amin,amax):
  p=(1-a)/2;q=1-p
  E=4*a/((1-a*a)*loglo(q/p))
  C.append([(0,1,-1),(p*p/q,1-(1+p)*p/q,-1+p/q),(0,E*u,E*(loglo(1/u)+Q(1,10**12)-1))])
  if amin>=Q(2,5):
   v=(a+Q(3,4))/(1-a)
   C[-1].append((0,1-v*p,v-1))
 ids=sorted(([1,2,3] if len(C[0])==4 else [0,1,2]),key=lambda j:sum(a0+u*a1+u*u*a2 for a0,a1,a2 in [C[0][j],C[1][j]]))
 for i in ids[:2]:
  for row in C:
   a0,a1,a2=row[i]
   if mid>Q(1,2):a0,a1=a0+a1+a2,-a1-2*a2
   yield a0,a1,a2
def setup(x,y,w,v,d):
 L=blend(x,y,w,v)
 U=arr([[floor(H*c) for c in row[0]] for row in L])
 K=arr([[floor(H*c) for c in row[1]] for row in L])
 J=arr([[floor(H*c) for c in row[2]] for row in L])
 t=arr([floor(W*row[3]) for row in L])
 bl=arr([[floor(Z*c) for c in row[4]] for row in L])
 bg=arr([[floor(Z*c) for c in row[5]] for row in L])
 def p(i):
  return [sum(z*c for z,c in zip(a[4],[Q(w[i],WT),Q(v[i],WT)])) for a in L]
 P=arr([floor(H*z) for z in p(63)])
 kl=arr([floor(W*z) for z in p(65)])
 den=[arr([floor(4*W*z) for z in p(i)]) for i in [12,43]]
 assert min(B.min() for B in den)>1000
 a0=Q(x,AT);a1=Q(y,AT)
 @lru_cache(None)
 def func(h,mid):
  O=[]
  for ww in [w,v]:
   g=[Q(t,WT) for t in ww]
   z=g[31*h:31*h+31]
   C,_,R,_,_,E,F,I,T=g[62:71]
   A0=0;A1=0;A2=z[9]
   for c,j in zip(z[15:],grid[h]):
    u=Q(j,100)
    if c and ((h==0 and u<mid) or (h==1 and u>mid)):
     f=(-c/u**2 if h else c/(1-u)**2)
     A0+=f*u**2;A1-=2*u*f;A2+=f
   # 0..1 label-free pieces of M, 2 cross times opposite label, 3..4 J slopes, 5..6 other J slopes
   O.append(([[z[0]-d*A0,z[2]+A0-d*A1,z[4]+A1-d*A2,A2],
          [z[1],z[3]],[0,R+(C if h else -C)],[z[5]+A0,z[7]+A1,A2],[z[6]],
          [0,F+(E if h else -E)],[I+(T if h else -T)]], z[8]-A1, -2*A2))
  return O
 @lru_cache(None)
 def line(h,l,e):
  mid=(l+e)/2
  cc=list(caps(a0,a1,mid))
  A,J0,pow0=powers(l,e)
  mm=[];gg=[]
  for row,u0,u1 in func(h,mid):
   mm.append([peval(A,J0,poly) for poly in row])
   for b,c,k in cc: gg.append(peval(A,J0,[u0*b,u0*c+u1*b,u0*k+u1*c,u1*k]))
  ma,mb=dots(bl,arr(mm).reshape((2,-1)))
  ga,_=dots(bg,arr(gg)[[0,1,4,5]])
  gb,_=dots(bg,arr(gg)[[2,3,6,7]])
  ma=ma.reshape((N+1,7,10));mb=mb.reshape((N+1,7,10))
  for check in (ma,mb,ga,gb):safe(check,5000*W)
  ma[:,0,:]+=np.minimum(ga,0)
  alt=powers(1-e,1-l)[2][:,::-1] if h else pow0
  return ma,mb,pow0[1],alt,np.minimum(gb,0)-np.minimum(ga,0)
 return U,K,J,t,P,kl,den,line,tailparams(x,y,w,v,d)

def block(C,xx,yy):
 # Bivariate power sum, entries C floor at H
 assert mx(C)<1000*H and mx(xx)<=H and mx(yy)<=H
 A=xx[:,:C.shape[1],:].transpose(0,2,1)[:,None,:,:];B=yy[:,:C.shape[1],:][:,None,::-1,:]
 E=C[None,:,None,:]
 F=E*A
 L=(F+np.minimum(0,E))//H
 R=-((-F-np.maximum(0,E+1)-A)//H)
 assert (max(mx(L),mx(R))+1)*(H+1)*C.shape[1]<2**62
 lo=(L@B+np.minimum(L,0).sum(axis=-1,keepdims=True))//(H*H//W)
 hi=-((-R@B-np.maximum(R,0).sum(axis=-1,keepdims=True))//(H*H//W))
 return lo,hi
def spatial(x,y,w,v,d,verbose=False):
 U,K,J,t,P,kl,den,line,TP=setup(x,y,w,v,d)
 def run(rect):
  X=[line(0,*r[:2]) for r in rect]
  Y=[line(1,*r[2:4]) for r in rect]
  L,R,cX,xp,kAlt=[arr(z) for z in zip(*X)]
  G,I,cY,yp,lAlt=[arr(z) for z in zip(*Y)]
  f,_=block(U,xp,yp)
  g0,g1=block(K,xp,yp)
  j0,j1=block(J,xp,yp)
  cy=arr([np.stack((u,u)) for u in cY])
  cx=arr([np.stack((u,u)) for u in cX])
  pv,_=block(np.stack((P,np.zeros_like(P)),axis=1),cx,cy)
  for z in [L,R,G,I,g0,g1,j0,j1,f,t,pv,kl,kAlt,lAlt]:safe(z,2500*W)
  deb=d.numerator; de=d.denominator
  assert de<=1000
  f+=t[None,:,None,None]+pv+((de-deb)*j0-deb*g1)//de
  ok=np.ones(len(rect),dtype=bool)
  for k in [0,1]:
   for l in [0,1]:
    M=f+(L[:,:,0]+k*L[:,:,1]+l*L[:,:,2])[:,:,:,None]+(G[:,:,0]+l*G[:,:,1]+k*G[:,:,2])[:,:,None,:]+(k*l)*kl[None,:,None,None]
    def term(B,S,i,m):
     return B+(S[0][:,:,i]+k*S[0][:,:,i+1])[:,:,:,None]+(S[1][:,:,m]+l*S[1][:,:,m+1])[:,:,None,:]
    lo=[term(g0,(L,G),3,5),term(j0,(L,G),5,3)]
    hi=[term(g1,(R,I),3,5),term(j1,(R,I),5,3)]
    slack=quartic(M,lo,hi,den,TP,cX,cY,k,l)
    yes=(slack>=0).all(axis=(1,2,3))
    for c in np.flatnonzero(~yes):
     sk=slack[c];a=kAlt[c,:,:,None];b=lAlt[c,:,None,:]
     if np.any(sk+np.maximum(a,0)+np.maximum(b,0)<0):continue
     safe(sk,10000*W)
     for weight in range(9):
      test=(8*sk+weight*b).min(axis=2)
      for z in range(9):
       if np.min(test+z*a[:,:,0])>=0:yes[c]=True;break
      if yes[c]:break
    ok&=yes
  return ok
 knots=[sorted(set([Q(0),Q(1,2),Q(1)]+[Q(z,100) for z,j,k in zip(g,w[i+15:i+31],v[i+15:i+31]) if j or k])) for g,i in zip(grid,[0,31])]
 def pairs(z):return list(zip(z,z[1:]))
 rect=[(a,b,c,h) for a,b in pairs(knots[0]) for c,h in pairs(knots[1])]
 ct=0
 for depth in range(20):
  if not rect:return True,ct
  nxt=[]
  for base in range(0,len(rect),28):
   sub=rect[base:base+28]
   for ok,(l,e,u,v0) in zip(run(sub),sub):
    if ok:ct+=1
    elif e-l>=v0-u:nxt.extend([(l,(l+e)/2,u,v0),((l+e)/2,e,u,v0)])
    else:nxt.extend([(l,e,u,(u+v0)/2),(l,e,(u+v0)/2,v0)])
  if verbose:print(depth,len(rect),len(nxt),line.cache_info(),flush=True)
  if len(nxt)>200:return False,ct
  rect=nxt
 return len(rect)==0,ct
def tailparams(x,y,w,v,d):
 p=[AT-x,AT-y];q=[AT+x,AT+y];a=[x,y]
 B=[l+r for l,r in zip(mul(*([q]*9)),mul(*([p]*9)))]
 b=[B[0]]
 for i in range(1,9):b.append(B[i]-b[-1])
 assert b[-1]==B[-1]
 tB=mul(p,q,b);T=elev(tB)
 def C(i,j=0):
  z=elev(tB,[w[71+i],v[71+i]],*([a]*j))
  return [Q(u,h*AT**j*WT) for u,h in zip(z,T)]
 # dimensions: label pair, scalar coefficients, Bernstein controls
 X=[C(i) for i in range(21)]
 X8=C(8,2);X9=C(9,2);Z3=C(13,3);Z1=C(13,1)
 def controls(k,l):
  out=[]
  for i in range(N+1):
   c=[r[i] for r in X]
   T2=sum(2*q*f for q,f in zip(PS,c[17:]))
   M1=c[0]+k*c[1]+l*c[2]
   M2=c[7]-k*X8[i]-l*X9[i]+d*(X8[i]+X9[i]-c[8]-c[9]+c[10]+c[11])
   M3=c[12]-(k-l)*(Z3[i]+T2)
   M4=T2-Z1[i]+Z3[i]
   out.append([floor(W*r) for r in [M1,c[3],c[4],M2,c[8]-c[10],c[9]-c[11],M3,c[13],-c[13],M4,c[5],c[6],c[10],c[11]]])
  Q0=arr(out)
  safe(Q0,200*W)
  return Q0.T[None,:,:,None,None]
 return [[controls(k,l) for l in (0,1)] for k in (0,1)]
def quartic(M,lo,hi,den,C,cx,cy,k,l):
 T=C[k][l][0]
 x=cx[:,None,:,None];y=cy[:,None,None,:]
 def linear(i):
  p,r,s=T[i:i+3]
  f=r*x+s*y
  L=p+(f+np.minimum(r,0)+np.minimum(s,0))//H
  U=p+1-((-f-x-y-np.maximum(r+1,0)-np.maximum(s+1,0))//H)
  return L,U
 dmin,dmax=linear(0)
 c,_=linear(3)
 bmin,bmax=linear(6)
 a=T[9].copy()
 def prod(l,r,p,q):
  h=l*p;j=l*q;u=r*p;v=r*q
  return np.minimum(np.minimum(h,j),np.minimum(u,v)),np.maximum(np.maximum(h,j),np.maximum(u,v))
 for i in [0,1]:
  n,o=lo[i],hi[i]
  safe(n,1500*W);safe(o,1500*W)
  v=den[i][None,:,None,None]
  M=M+((-np.maximum(-n,o)**2)//v)
  f=T[10+i];g=T[12+i]
  j,u=prod(n,o,f,f+1)
  dmin=dmin+((-2*u)//v);dmax=dmax-((2*j)//v)
  j,u=prod(n,o,g,g+1)
  c=c+((-2*u-np.maximum(-f,f+1)**2)//v)
  j,u=prod(f,f+1,g,g+1)
  bmin=bmin+((-2*u)//v);bmax=bmax-((2*j)//v)
  a=a+((-np.maximum(-g,g+1)**2)//v)
 for z in (bmin,bmax,c,dmin,dmax,a,M):safe(z,1200*W)
 if np.min(a)<=0:return np.full_like(M,-10**13)
 def threshold(b,d):
  # A floating proposal for a Gram witness, converted to integer and checked exactly
  disc=c*c-3*b*d+12*a*M
  z=(c-np.sqrt(np.maximum(0,disc)).astype(np.int64))//6
  safe(z,1200*W)
  U=c-2*z+((-b*b)//(4*a))
  V=(z*z+a-1)//a
  B=(np.abs(a*d-b*z)+2*a-1)//(2*a)
  # reject impossible or excessively large intermediates before squaring
  valid=(U>=0)&(B<2**30)&((U>0)|(B==0))
  B=np.minimum(B,2**30)
  U=np.maximum(1,U)
  return np.where(valid,V+(B*B+U-1)//U,10**15)
 # positive L use both lower odd coefficients, negative L both upper
 return M-np.maximum(threshold(bmin,dmin),threshold(bmax,dmax))
def margin(w,v,x,y,d,l,h):
 # Price adjusted for the anchor d, all d' in [l,h]
 # E L^2 [K-rk-t*d]=(1-r)(d'-d)*E L^2; E L^2 [J-K+d]=2(d-d')*E L^2
 # Bound by Wmax for positive excursions; convex upper envelope in d'.
 # angular Bernstein controls of the slope
 a=[x,y];R=mul(a,a)
 slope=mul([AT*AT-R[0],2*AT*AT-R[1],AT*AT-R[2]],[u[79]+u[80] for u in [w,v]])
 sub=mul([AT*AT,2*AT*AT,AT*AT],[2*(u[81]+u[82]) for u in [w,v]])
 S=[Q(t-z,comb(3,i)*AT*AT) for i,(t,z) in enumerate(zip(slope,sub))]
 vals=[]
 for i in range(4):
  def point(r):return ((3-i)*cost(w,d,r)+i*cost(v,d,r))/3
  z0=point(l);z2=point(h);z1=2*point((l+h)/2)-(z0+z2)/2
  vals.extend(z+CAP*max(0,S[i]*(r-d)) for z,r in zip([z0,z1,z2],[l,(l+h)/2,h]))
 return -ceil(max(vals))
def check(row):
 l,h,x,y,g,w,v=row
 assert all(type(i) is int for i in [l,h,x,y,g,*w,*v])
 assert 200<=l<h<=225 and 200<=g<=225 and 4200<=x<y<=8500
 d=Q(g,1000);w=tuple(w);v=tuple(v)
 for z in (w,v):
  assert len(z)==92 and z[85:88]==(0,0,0) and min(z[88:])>=0
  for i in [0,31]:assert min(z[i+11:i+31])>=0 and z[i+12]>=10**6
 assert margin(w,v,x,y,d,Q(l,1000),Q(h,1000))*128*((1+Q(x,AT))/2)**9 >= WT//1000
 assert spec(x,y,w,v)[0]==0
 ok,ct=spatial(x,y,w,v,d)
 assert ok,(l,h,x,y,g)
 return ct
def cover(rows):
 ds=sorted(set([200,225]+[i for row in rows for i in row[:2]]))
 for l,h in zip(ds,ds[1:]):
  a=4200
  for x,y in sorted((row[2],row[3]) for row in rows if row[0]<=l and h<=row[1]):
   if x<=a:a=max(a,y)
  assert a==8500,(l,h,a)
if __name__=='__main__':
 if not __debug__:raise RuntimeError("Assertions required")
 rows=json.loads(Path(__file__).with_name('table55.json').read_text())
 cover(rows)
 count=0
 for row in rows:
  ct=check(row);count+=ct
  print(*row[:5],ct,flush=True)
 print('PASS',len(rows),'boxes',count,'spatial leaves')
