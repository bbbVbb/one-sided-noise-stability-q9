"""Near-joint 2x2 adjacent verification. Run with assertions enabled."""
from pathlib import Path
from fractions import Fraction as Q
from math import comb,ceil,floor,lcm
from functools import lru_cache
import numpy as np,sys,json
import verify55 as core
from verify55 import WT, AT, N, Z, mul, elev, blend, safe, mx, arr, grid, caps
W=2**23;H=2**25
def dots(C,F):
 # C shape (parameter, k), coeffs floor at Z, nonnegative
 # F shape (k,...), entries floor at H
 safe(C,15*Z)
 assert C.min()>=0 and (mx(C)+1)*(mx(F)+1)*C.shape[1]<2**62
 P=C@F
 lo=(P+np.minimum(0,F).sum(axis=0))//(Z*(H//W))
 hi=-((-P-np.maximum(0,F+1).sum(axis=0)-C.sum(axis=1)[:,None])//(Z*(H//W)))
 return lo,hi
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
PS=[Q(i,1000) for i in range(125,401,25)]
ADJ=[(u,v,i,j) for u,v in [(0,1),(0,2),(1,1),(1,2)] for i in (0,1) for j in (0,1) if u!=v or i<=j]
def constants(l,h,L,U,mode):
 m2=(1-2*l)**2
 lo=max(Q(0),L-m2)
 hi=U-(1-2*h)**2
 assert 0<=lo<hi and mode in [0,1,2]
 if mode==2:
  assert hi<=Q(54,100) and m2<=Q(1,5)
  return hi,Q(9,5),Q(-17,10),Q(29,100)
 if mode==0:return hi,2*hi,Q(0),Q(0)
 c=max(3*lo,9*lo-6*m2)
 def f(u):return 6*u**3-3*c*u**2
 alpha=(f(hi)-f(lo))/(hi-lo)
 beta=f(lo)-alpha*lo+max(0,3*c-18*lo)*(hi-lo)**2/4
 return hi,c,alpha,beta

def setup(x,y,w,v,d,Cub):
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
  return ma,mb,pow0[1:3],alt,np.minimum(gb,0)-np.minimum(ga,0)
 return U,K,J,t,P,kl,den,line,tailparams(x,y,w,v,d,Cub)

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
def spatial(x,y,w,v,d,Cub,verbose=False):
 U,K,J,t,P,kl,den,line,TP=setup(x,y,w,v,d,Cub)
 def run(rect):
  X=[line(0,*r[:2]) for r in rect]
  Y=[line(1,*r[2:4]) for r in rect]
  L,R,cX,xp,kAlt=[arr(z) for z in zip(*X)]
  G,I,cY,yp,lAlt=[arr(z) for z in zip(*Y)]
  f,_=block(U,xp,yp)
  g0,g1=block(K,xp,yp)
  j0,j1=block(J,xp,yp)
  cy=arr([np.stack((u,u)) for u in cY[:,0]])
  cx=arr([np.stack((u,u)) for u in cX[:,0]])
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
def tailparams(x,y,w,v,d,Cub):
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
 X=[C(i) for i in range(44)]
 X8=C(8,2);X9=C(9,2);Z3=C(13,3);Z1=C(13,1)
 # For each x and y multiplier the compensator factors have degree <= 3.
 extra=[]
 for h,(u,vv,i,j) in enumerate(ADJ,29):
  G=[Q(0)]*len(T)
  U=[Q(0)]*len(T)
  if u!=2:G=C(h,int(u!=0)+2*int(vv!=0))
  if vv!=2:U=C(h,int(vv!=0)+2*int(u!=0))
  extra.append((u,vv,i,j,X[h],G,U))
 def controls(k,l):
  out=[]
  for i in range(N+1):
   c=[r[i] for r in X]
   T2=sum(2*q*f for q,f in zip(PS,c[17:29]))
   M1=c[0]+k*c[1]+l*c[2]
   M2=c[7]-k*X8[i]-l*X9[i]+d*(X8[i]+X9[i]-c[8]-c[9]+c[10]+c[11])
   M3=c[12]-(k-l)*(Z3[i]+T2)
   M4=c[14]+T2-Z1[i]+Z3[i]-Cub*sum(q*q*f for q,f in zip(PS,c[17:29]))
   L=[M1,c[3],c[4],Q(0),Q(0),Q(0)]
   J=[[c[5],Q(0),Q(0)],[c[6],Q(0),Q(0)]]
   O=[k-d,l-d]
   for u,v,h,j,X0,G,U in extra:
    M2-=(G[i]*(1-2*h)*O[j]+U[i]*(1-2*j)*O[h])/2
    lam=X0[i]
    if v==2:
     J[j][0]+=lam*(O[h] if u==0 else -d)
     if u==1:J[j][1+h]+=lam
    elif u==0:
     L[0]-=lam*d*O[h];L[1+j]+=lam*O[h]
    else:
     L[0]+=lam*d*d;L[1+j]-=lam*d;L[1+h]-=lam*d;L[3+j+h]+=lam
   out.append([floor(W*r) for r in [*L,M2,c[8]-c[10],c[9]-c[11],M3,c[13],-c[13],M4,*J[0],*J[1],c[10],c[11]]])
  Q0=arr(out)
  safe(Q0,200*W);safe(Q0[:,19:],200*2**19)
  return Q0.T[None,:,:,None,None]
 return [[controls(k,l) for l in (0,1)] for k in (0,1)]
def quartic(M,lo,hi,den,C,cx,cy,k,l):
 T=C[k][l][0]
 x=cx[:,None,0,:,None];y=cy[:,None,0,None,:]
 xx=cx[:,None,1,:,None];yy=cy[:,None,1,None,:]
 xy=(x*y)//H
 def poly(t,us):
  l=r=0
  for coeff,u in zip(T[t+1:t+1+len(us)],us):
   k=3 if u is xy else 1
   block=coeff*u
   l=l+block+k*np.minimum(0,coeff)
   r=r+block+u+k*np.maximum(0,coeff+1)
  return T[t]+l//H,T[t]+1-((-r)//H)
 dmin,dmax=poly(0,(x,y,xx,xy,yy))
 c,_=poly(6,(x,y))
 bmin,bmax=poly(9,(x,y))
 a=T[12].copy()
 def prod(l,r,p,q):
  h=l*p;j=l*q;u=r*p;v=r*q
  return np.minimum(np.minimum(h,j),np.minimum(u,v)),np.maximum(np.maximum(h,j),np.maximum(u,v))
 for i in [0,1]:
  n,o=lo[i],hi[i]
  safe(n,1500*2**19);safe(o,1500*2**19)
  v=den[i][None,:,None,None]
  M=M+((-np.maximum(-n,o)**2)//v)
  f,F=poly(13+3*i,(x,y));g=T[19+i];safe(f,610*2**19);safe(F,610*2**19)
  j,u=prod(n,o,f,F)
  dmin=dmin+((-2*u)//v);dmax=dmax-((2*j)//v)
  j,u=prod(n,o,g,g+1)
  c=c+((-2*u-np.maximum(-f,F)**2)//v)
  j,u=prod(f,F,g,g+1)
  bmin=bmin+((-2*u)//v);bmax=bmax-((2*j)//v)
  a=a+((-np.maximum(-g,g+1)**2)//v)
 for z in (bmin,bmax,c,dmin,dmax,a,M):safe(z,1200*2**19)
 if np.min(a)<=0:return np.full_like(M,-10**13)
 def threshold(b,d):
  # A floating proposal for a Gram witness, converted to integer and checked exactly
  disc=c*c-3*b*d+12*a*M
  z=(c-np.sqrt(np.maximum(0,disc)).astype(np.int64))//6
  safe(z,1200*2**19)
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

def margin(w,v,x,y,d,l,h,L,U,mode):
 wh,cub,alpha,beta=constants(l,h,L,U,mode)
 R=mul([x,y],[x,y])
 slope=mul([AT*AT-R[0],2*AT*AT-R[1],AT*AT-R[2]],[u[79]+u[80] for u in (w,v)])
 sub=mul([AT*AT,2*AT*AT,AT*AT],[2*(u[81]+u[82]) for u in (w,v)])
 vals=[]
 for i in range(4):
  z=sum(c*c*Q((3-i)*u+i*t,3) for c,u,t in zip(PS,w[88:100],v[88:100]))
  def price(r):return ((3-i)*core.cost(w,d,r)+i*core.cost(v,d,r))/3+beta*z+wh*wh*((3-i)*w[85]+i*v[85])
  A=price(l);C=price(h);B=2*price((l+h)/2)-(A+C)/2
  base=mul([1,1],[A,2*B,C])
  s=Q(slope[i]-sub[i],comb(3,i)*AT*AT)
  f=Q((3-i)*w[86]+i*v[86],3)+alpha*z
  for cap in (L,U):
   if cap==L and L<=(1-2*h)**2:
    c=[0,0,0]
   else:c=[cap*j-t for j,t in zip((1,2,1),mul([1-2*l,1-2*h],[1-2*l,1-2*h]))]
   cost=mul([f+s*(l-d),f+s*(h-d)],c)
   vals.extend((a+b)/comb(3,j) for j,(a,b) in enumerate(zip(base,cost)))
 return -ceil(max(vals))

def spec(x,y,w,v,d,l,h,cap):
 p=str(Path(__file__).resolve().parent.parent/'orbitplus')
 if p not in sys.path:sys.path.insert(0,p)
 import block as mod
 return mod.spec(x,y,w,v,d,l,h,cap)
def check(row):
 l,h,x,y,g,L,U,mode,w,v=row
 assert all(type(i) is int for i in [l,h,x,y,g,L,U,mode,*w,*v])
 assert 250<=l<h<=500 and 250<=g<=500 and 4000<=x<y<=9500 and 0<=L<U<=750
 d=Q(g,1000);w=tuple(w);v=tuple(v)
 for z in (w,v):
  assert len(z)==115 and z[85]>=0 and z[87]==0 and min(z[88:100])>=0 and max(map(abs,z))<=200*WT
  for i in [0,31]:assert min(z[i+11:i+31])>=0 and z[i+12]>=10**6
 l,h,L,U=[Q(i,1000) for i in (l,h,L,U)]
 cap,cub,alpha,beta=constants(l,h,L,U,mode)
 assert margin(w,v,x,y,d,l,h,L,U,mode)*128*((1+Q(x,AT))/2)**9 >= WT//1000
 assert spec(x,y,w,v,d,l,h,cap)==0
 ok,ct=spatial(x,y,w,v,d,cub)
 assert ok,row[:8]
 return ct



def cover(rows):
 endpoints=sorted(set([250,300]+[q for row in rows for q in row[:2]]))
 for l,h in zip(endpoints,endpoints[1:]):
  x0=4200
  for row in sorted((c for c in rows if c[0]<=l and h<=c[1]),key=lambda t:t[2]):
   assert row[5]==0 and row[6]==700
   if row[2]<=x0:x0=max(x0,row[3])
  assert x0>=8000,(l,h,x0)
if __name__=="__main__":
 if not __debug__:raise RuntimeError("Assertions required")
 rows=json.loads(Path(__file__).with_name("table40.json").read_text())
 count=0
 for row in rows:
  assert 250<=row[0]<row[1]<=300 and row[7] in (0,2)
  ct=check(row);count+=ct
  print(*row[:8],ct,flush=True)
 cover(rows)
 print('PASS',len(rows),'boxes',count,'spatial leaves')
