import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from scipy.optimize import linprog,minimize
import sys,json,os,math
from math import pi
T0s=[.2,.4,.6,.85,1.,1.25,1.5,2.]
JS=38+len(T0s)
EX=JS+7
VT=[-.25,.25,-.75,.75,-2.,2.,-6.,6.]
CUT=EX+14+len(VT)
from scipy.linalg import eigh_tridiagonal

def model(a,H=0.25,order=9,tag=0,mb=.72,ml=.5,W=.75,Wlo=0,C=0,KL=1,ts=[.1,.35,.6,-.0,-.25,-.5,-.8,.8],S9=False,half=False,cuts=[-0.75,-.5,-.25,0,.25,.5,.65,.75,.8,.85,.9,.95,.975,.99]):
 r=a*a;K=a*np.sqrt(W/(1-r));F=0.5*((1+a)**order+(1-a)**order)*2**(8-order)
 k=np.arange(246)
 ne=np.arange(1,len(k))
 ev=ne+ne%2;od=2*ne+1-ev
 te=a**ev;to=a**od;ee=(ev-1)*(1-r)*te;oo=(od-1)*(1-r)*to
 co=np.c_[te,to,ee,oo,te*to,ee*to,te*oo]
 h1=co[0].copy()
 off=co*np.sqrt(W*(ne+1))[:,None]
 off[0]=0

 I=(k==0).astype(float);E=k%2;O=1-E;T=a**(k+1);J=(1-r)*k*T
 n=CUT+len(ts)+S9+half+len(cuts)
 Y=np.zeros((len(k),n));Y[:,0]=1
 Y[:,4:14]=np.array([E*T*T,O*T*T,E*T,O*T,E,E*T*J,O*T*J,E*J,O*J,1-T*T-(1-r)*(k+1)*r**k]).T
 Y[:,15:18]=np.array([I,I,a*I]).T;Y[:,20:29]=np.array([E*J*J,O*J*J,2*(1-r)*r*r*(2.2*(1-I)+2.65*(k==2)-1),I*0+.8,-a*I,W-I,1.5484-2*I-(k==1),-a*I,-a*I]).T
 Y[:,29]=I-Wlo
 Y[:,22]-=2*(1-r)*r*r*.039*(1-W)
 if H>0:Y[:,24]-=H*a*(W-I)
 Y[:,30]=.75-I-.43*E if mb==.5 else 1-mb+mb*mb-I-.5*E
 Y[:,31]=-2*(1-r)*r*r*(ml*ml+r*r*.5*max(0,min(2*t-(1-Wlo)/(1-t) for t in (ml,mb)))**2)**2
 D=min((Wlo-t*t)/(1-t)-(1-t) for t in [ml,mb]); Y[:,32]=(k==2)-.5*max(0,D)**2
 if tag:
  t=tag/10000;lam=2*t-.27/(1-t);Y[:,32]=(k==2)-lam*(2*t-(1-I)/(1-t))+.5*lam**2
 Y[:,32]=a*(1-r)*((1+a)**8-(1-a)**8)/2
 Y[:,30]=.75-I-.43*E+max(0,mb-.5)*math.exp(-4.9*(Wlo-mb**2))
 Y[:,35]=3*(Wlo+W)*I-3*W*Wlo-2*mb**2*I
 Y[:,36]=-a*(1-r)*I
 mid=(W+Wlo)/2; U=3*Wlo-2*mb*mb
 Y[:,37]=-3*(1-r)*r*r*mid*(2*I-mid)
 # 6w^3 -9*U*w^2 <= its tangent if U>=2W
 T0=.4
 for l,T0 in enumerate(T0s,38):
  Y[:,l]=(k==2)+T0**2*(mid**2*(6*mid-9*U)+18*mid*(mid-U)*(I-mid)+max(0,18*W-9*U)*((W-Wlo)/2)**2)
 # V and |L|
 Y[:,74]=.677-I-.2*E
 term=3*(W+Wlo)-4*mb**2;budget=W*(3*(W-Wlo)+4*mb**2)
 for ii,c in enumerate(VT,66):Y[:,ii]=r*(1-r)*((k==1)/(2*abs(c))+abs(c)*budget**2)
 x=mb/np.sqrt(Wlo)
 tc=.25+x*x/8+.798*x*np.exp(-1/(2*x*x))+.798*.858*(2/np.pi**2*np.exp(-np.pi**2/(16*x*x))+1.773*x*(.08+.18*x*x))
 Y[:,23]=.797885*(np.sqrt(mid)+(I-mid)/(2*np.sqrt(mid))+tc*mb**2*((W-I)/np.sqrt(Wlo)+(I-Wlo)/np.sqrt(W))/(W-Wlo))
 def rows(u,v,e,L,je,jo,b1,b2):
  H1=1-u*u-b1*b1;H2=1-v*v-b2*b2
  m2=(u*u+v*v)*.5;n2=(u*u-v*v)*.5
  m3=(u**3+v**3)*.5;n3=(u**3-v**3)*.5;m4=(u**4+v**4)*.5
  y=(u+v)*.5;z=(u-v)*.5;o=1-e*e
  A=[1,y,e,je,y*y,z*z,e*y,o*z,e*e,je*y,jo*z,je*e,jo*o,(H1+H2)*.5,r*(u*H1+v*H2)+(1+r)*m3+je*m2+jo*n2,
   L*L,L*o,L*z,L*jo,L*L*(y-r*e),je*je,jo*jo,1.5*r*(u*u*H1+v*v*H2)-3*r*m2+(1+2*r)*m4+je*m3+jo*n3,
   np.abs(L),y*z*L-K*.5*((1+u)*b1+(1+v)*b2),0,0,-K*.5*(b1+b2),-y*z*L-K*.5*((1-u)*b1+(1-v)*b2),0,0,1.5*r*(u*u*H1+v*v*H2)-3*r*m2+(1+2*r)*m4+je*m3+jo*n3,0]
  A[32]=.5*((1+u)**8*((1-r)*u+je+jo)+(1+v)**8*((1-r)*v+je-jo))
  A[30]=e*e*L*L
  A.extend([L*L*(je-(1-r)*y),L**3*(z-a**3*o-a*(1-r)*L),L**4,L*(y*jo-z*je)-K*(1-r)*.5*((1+v)*b1+(1+u)*b2)])
  A.append(A[22]-(1-r)*r*r*L**4)
  for t0 in T0s:A.append((2*t0-3*t0*t0*U)*L**4-2*t0*o*L**3)
  for i,x0 in enumerate([o*y, e*z, o*je, e*jo, y*z, z*je, y*jo]):
   A.append(L*x0-h1[i]*e*L*L)
  A.extend([L*L*e*e,L*L*o,L*L*e*y,L*L*o*z,L*L*y*y,L*L*z*z,L**4,L**3*o,L*L*e])
  A.extend([L**2*e*je,L**2*o*jo,L**2*y*je,L**2*z*jo])
  for c in VT:A.append(math.copysign(1,c)*(L**4*(y-r*r*e)-r*(1-r)*term*e*L**2))
  A.append(0)
  for t in ts:
   s=math.copysign(1,t);l=np.maximum(0,s*(u-t));q=np.maximum(0,s*(v-t))
   A.append(s*.25*L*(l*l-q*q)-K*.5*(l*b1+q*b2))
  for c in cuts:
   s=math.copysign(1,c)
   du=np.maximum(0,s*(u-c));dv=np.maximum(0,s*(v-c))
   A.append((s*(((1-r)*u+je+jo)*du**2+((1-r)*v+je-jo)*dv**2)/2-r*(du*b1*b1+dv*b2*b2))/(1-abs(c))**2)
  if S9:A.append(((1+u)**9+(1-u)**9+(1+v)**9+(1-v)**9-2*((1+a)**9+(1-a)**9))*.25)
  if half:A.append(.5*(np.sqrt(1+a)+np.sqrt(1-a)-np.sqrt(1-u)-np.sqrt(1-v)))
  A.append(-1)
  return np.stack(np.broadcast_arrays(*A),axis=-1),-F+((1+u)**order+(1+v)**order)*.5*2**(8-order)-7*y
 def opt(u,v,e,p,full=False):
  y=(u+v)*.5;z=(u-v)*.5;o=1-e*e
  m2=(u*u+v*v)*.5;n2=(u*u-v*v)*.5
  m3=(u**3+v**3)*.5;n3=(u**3-v**3)*.5;m4=(u**4+v**4)*.5
  BE=p[3]+p[9]*y+p[11]*e+p[14]*m2+(p[22]+p[31]+p[37])*m3
  BO=p[10]*z+p[12]*o+p[14]*n2+(p[22]+p[31]+p[37])*n3
  cst=0
  zu=zv=0
  for ci,c in enumerate(cuts,CUT+len(ts)):
   if p[ci]==0:continue
   s=math.copysign(1,c)
   du=np.maximum(0,s*(u-c));dv=np.maximum(0,s*(v-c))
   P=p[ci]/(1-abs(c))**2
   BE+=P*s*(du**2+dv**2)/2
   BO+=P*s*(du**2-dv**2)/2
   cst+=P*s*(1-r)*(u*du**2+v*dv**2)/2
   zu+=P*2*r*du;zv+=P*2*r*dv
  BE+=.5*p[32]*((1+u)**8+(1+v)**8)
  BO+=.5*p[32]*((1+u)**8-(1+v)**8)
  cst+=.5*p[32]*(1-r)*(u*(1+u)**8+v*(1+v)**8)
  coef=p[JS:EX]
  em=-p[36]*z+coef[2]*o+coef[5]*z
  om=p[18]+p[36]*y+coef[3]*e+coef[6]*y
  a4=p[35]-a*(1-r)*p[34]-p[33]**2/(4*p[20])
  a3=p[34]*(z-a**3*o)-p[33]*em/(2*p[20])
  a4-=p[37]*(1-r)*r*r
  for l,t0 in enumerate(T0s,38):
   a3-=2*t0*p[l]*o
   a4+=p[l]*(2*t0-3*t0*t0*U)
  A=p[15]+p[19]*(y-r*e)-om**2/(4*p[21])+p[30]*e*e-p[33]*(1-r)*y-(em**2+2*p[33]*BE)/(4*p[20])
  B=p[16]*o+p[17]*z+(p[24]-p[28])*y*z-om*BO/(2*p[21])-em*BE/(2*p[20])
  A-=(coef@h1)*e
  c=p[EX:CUT]
  A+=c[0]*e*e+c[1]*o+c[2]*e*y+c[3]*o*z+c[4]*y*y+c[5]*z*z+c[8]*e
  a4+=c[6]
  a3+=c[7]*o
  B+=coef[0]*o*y+coef[1]*e*z+coef[4]*y*z
  g1=p[24]*(1+u)+p[27]+p[28]*(1-u);g2=p[24]*(1+v)+p[27]+p[28]*(1-v)
  for ci,t in enumerate(ts,CUT):
   if p[ci]==0:continue
   s=math.copysign(1,t);l=np.maximum(0,s*(u-t));q=np.maximum(0,s*(v-t))
   B+=s*.25*p[ci]*(l*l-q*q)
   g1+=p[ci]*l;g2+=p[ci]*q
  g1+=p[36]*(1-r)*(1+v);g2+=p[36]*(1-r)*(1+u)
  V=sum(p[66+i]*math.copysign(1,c) for i,c in enumerate(VT))
  A-=r*(1-r)*term*e*V
  e2=e*p[62]+y*p[64]+p[33]
  o2=o*p[63]+z*p[65]
  a4=a4+V*(y-r*r*e)-(e2*e2-p[33]**2)/(4*p[20])-o2*o2/(4*p[21])
  a3=a3-(e2-p[33])*em/(2*p[20])-o2*om/(2*p[21])
  A-=(e2-p[33])*BE/(2*p[20])+o2*BO/(2*p[21])
  L,Fc=absargmin(np.maximum(1e-8,a4),a3,A,B,max(p[23],0.))
  L=np.clip(L,-7,7) if full else L
  je=-.5*(BE+em*L+e2*L**2)/p[20];jo=-.5*(BO+om*L+o2*L**2)/p[21]
  def b(t,g,zeta):
   Z=p[13]+2*r*p[14]*t+3*r*(p[22]+p[31]+p[37])*t*t+zeta
   x=1-abs(t)
   cap=1-t*t-(1-a)/(1+a)*(1+abs(t))*np.maximum(0,a-abs(t))
   if a>=.4:cap=np.minimum(cap,1-t*t-(a+.75)*x*(np.abs(t)-a)/(1-a))
   if KL:
    if KL==1:cap=np.minimum(cap,2*x*x*np.log(2/np.maximum(x,1e-60))/(1-r))
    if KL==2:cap=np.minimum(cap,4*a/np.log((1+a)/(1-a))*x*x*np.log(2/np.maximum(x,1e-60))/(1-r))
    if KL==3:cap=np.minimum(cap,2*x*(.05+2.7*x)/(1-r))
   cap=np.sqrt(np.maximum(0,cap))
   return np.where(Z>=0,cap,np.minimum(cap,K*g/(2*np.maximum(1e-10,-Z))))
  b1=b(u,g1,zu);b2=b(v,g2,zv)
  if full:return rows(u,v,e,L,je,jo,b1,b2)
  def Bterm(h,b,g):return (p[13]+2*r*p[14]*h+3*r*(p[22]+p[31]+p[37])*h*h)*(1-h*h-b*b)-K*g*b
  ans=F-((1+u)**order+(1+v)**order)*.5*2**(8-order)+7*y+p[0]+p[1]*y+p[2]*e+p[4]*y*y+p[5]*z*z+p[6]*e*y+p[7]*o*z+p[8]*e*e+p[14]*(1+r)*m3+(p[22]+p[31]+p[37])*(-3*r*m2+(1+2*r)*m4)-(BE*BE/p[20]+BO*BO/p[21])/4.+((a4*L+a3)*L+A)*L*L+B*L+.5*(Bterm(u,b1,g1)+Bterm(v,b2,g2))
  ans+=p[23]*np.abs(L)+cst-.5*(zu*b1**2+zv*b2**2)
  if S9:ans+=p[33+len(ts)+len(cuts)]*((1+u)**9+(1-u)**9+(1+v)**9+(1-v)**9-2*((1+a)**9+(1-a)**9))*.25
  if half:ans+=p[-1]*.5*(np.sqrt(1+a)+np.sqrt(1-a)-np.sqrt(1-u)-np.sqrt(1-v))
  return ans
 opt.a=a
 return rows,opt,Y,off
from pathlib import Path

def quartic_argmin(A,B,C,D):
 shift=B/(4*A)
 p=C/(2*A)-3*shift**2
 q=D/(4*A)-shift*C/(2*A)+2*shift**3
 disc=(q/2)**2+(p/3)**3
 root=np.sqrt(np.maximum(disc,0))
 t=np.cbrt(-q/2+root)+np.cbrt(-q/2-root)
 beta=np.sqrt(np.maximum(-p/3,1.e-24))
 v=np.arccos(np.clip(abs(q)/(2*beta**3),0.,1.))/3
 ss=-np.where(q>0,1,-1)*2*beta*np.cos(v)
 return np.where(disc>=0,t,ss)-shift

def absargmin(A,B,C,D,E):
 def half(b,d):
  shift=b/(4*A)
  p=C/(2*A)-3*shift**2
  q=d/(4*A)-shift*C/(2*A)+2*shift**3
  disc=(q/2)**2+(p/3)**3
  root=np.sqrt(np.maximum(disc,0))
  t=np.cbrt(-q/2+root)+np.cbrt(-q/2-root)
  beta=np.sqrt(np.maximum(-p/3,1.e-24))
  v=np.arccos(np.clip(-q/(2*beta**3),-1.,1.))/3
  r1=np.maximum(0,np.where(disc>=0,t,2*beta*np.cos(v))-shift)
  r2=np.maximum(0,np.where(disc>=0,t,2*beta*np.cos(v+2*np.pi/3))-shift)
  def val(x):return (((A*x+b)*x+C)*x+d)*x
  a1,a2=val(r1),val(r2)
  m=np.minimum(a1,a2)
  return np.where(m>0,0,np.where(a1<a2,r1,r2)),np.minimum(m,0)
 x,y=half(B,D+E);z,w=half(-B,-D+E)
 return np.where(y<w,x,-z),np.minimum(y,w)

import warnings,multiprocessing as mp
warnings.filterwarnings('ignore')
parent=Path(__file__).resolve().parent
old=parent.parent/'prior'/'Seventh'/'tables'
def refine(opt,p,margin):
 T=np.unique(np.r_[np.linspace(-pi/2,pi/2,35),-np.arcsin(opt.a),np.arcsin(opt.a)])
 X,Z=np.meshgrid(T,T)
 pts=[]
 for e in [-1,0,1]:
  vv=opt(np.sin(X),np.sin(Z),e,p)
  loc=vv<margin+.2
  for j in [-1,1]:
   for k in range(2):loc &= (vv<=np.roll(vv,j,k)) | (np.indices(vv.shape)[k]==(0 if j==1 else len(T)-1))
  if not np.any(loc):loc=vv==np.min(vv)
  pts.extend(zip(X[loc],Z[loc],[e]*np.sum(loc)))
 x,z,e=np.array(pts).T
 for i in range(7):
  w=.05*.43**i
  X=x[:,None]+w*np.tile(np.arange(-2,3),5)
  Z=z[:,None]+w*np.repeat(np.arange(-2,3),5)
  v=opt(np.sin(X),np.sin(Z),e[:,None],p)
  sel=(np.arange(len(v)),np.argmin(v,axis=1))
  x=X[sel];z=Z[sel]
 aa,bb=opt(np.sin(x),np.sin(z),e,p,True)
 pass
 return aa,bb,np.min(v)

sys.path.insert(0,str(parent/'csol'))
import clarabel as cl
from scipy import sparse as sp
def makecone(a,bm,w,Y,D=18,wl=0):
 if not wl:wl=w
 mid=(w+wl)*.5
 # Truncated exploration: keep g_1 through g_D and products at d=0..D+1
 n=Y.shape[1];N=n+5*D+2
 # PSD blocks M_d linear in dual coefficients. Need M_d<=0.
 T=np.zeros((D+3,3,3,N))
 T[1:D+1,0,0,:n]=Y[:D]
 # d=0 (M_0=w,H_0=a*w) constants charged against sum(mu).
 T[D+1:D+3,0,0,:n]=Y[-2:] if D%2==0 else Y[-2:][::-1]
 Q=T[1:D+3,0,0]
 Q[:,[EX+1,EX+3,EX+5,EX+6,EX+7]]+=np.outer(np.r_[2*mid-mid*mid,np.full(D+1,-mid*mid)],np.array([1,a,a*a,1,1]))
 Q[:,n]+=w*w
 # slot n intentionally unused, later fixed zero
 for d in range(1,D+1):
  A=T[d]
  G=np.array([1.,0,0])
  P=np.array([0,np.sqrt(w*d),0]) if d>1 else G*0
  R=np.array([0,0,np.sqrt(w*(d+1))]) if d<=D else G*0
  M=P+R;H=a**(d-1)*P+a**(d+1)*R
  def pr(x,y):return .5*(np.outer(x,y)+np.outer(y,x))
  def add(i,x,y,f=1):A[:,:,i]+=f*pr(x,y)
  z=1-d%2
  add(EX+z,M,M);add(EX+2+z,M,H);add(EX+4+z,H,H)
  JH=(1-a*a)*((d-2)*a**(d-1)*P+d*a**(d+1)*R)
  add(62+z,M,JH);add(64+z,H,JH)
  if d==2:
   add(EX+6,P,P);add(EX+7,P,M);add(EX+8,G,P)
  # 0= <g_odd, Lg_even>= <g_even,Lg_odd> ; one row suffices
  if d<=D and d%2:add(n+1,G,M)
  if d<=D:
   if d<D:add(n+2+(d-1)*5,G,R)
   if d>=2:
    e=d+d%2;o=2*d+1-e;t=a**e;u=a**o;j=t*(e-1)*(1-a*a);k=u*(o-1)*(1-a*a)
    for i,c in enumerate([t,u,j,k,t*u,j*u,t*k],JS):
     add(i,G,R,c*(.5 if d<D else 1))
  if d>1 and d<=D:
   add(n+2+(d-2)*5,G,P,-1)
   if d>=3:
    e=(d-1)+(d-1)%2;o=2*d-1-e;t=a**e;u=a**o;j=t*(e-1)*(1-a*a);k=u*(o-1)*(1-a*a)
    for i,c in enumerate([t,u,j,k,t*u,j*u,t*k],JS):
     add(i,G,P,c*.5)
  if d<=D:
   h=n+2+(d-1)*5
   # norm bounds for U g_d and D g_d
   if d<D:A[0,0,h+1]+=1;T[d+1,1,1,h+1]-=1
   if d>1:A[0,0,h+2]+=1;T[d-1,2,2,h+2]-=1
   # commutator
   if 2<=d<D:
    A[0,0,h+3]+=w
    A[0,0,h+4]-=wl-2*min(d*bm*bm,w)
    for sign,j in [(-1,h+3),(1,h+4)]:
     T[d+1,1,1,j]+=sign*(d+1)*w;T[d-1,2,2,j]-=sign*d*w
 # Truncate the auxiliary multipliers. Last norm charged to all tail masses.
 h=n+2+(D-1)*5
 T[D,2,2,h+1]-=1
 for d in [D+1,D+2]:
  A=T[d]
  A[0,0,h+1]+=1
  A[1,1,EX+1-d%2]+=1
  if d%2:A[0,1,n+1]=A[1,0,n+1]=.5
 C=[];sh=[]
 for d in range(1,D+3):
  active=[j for j in range(3) if np.max(abs(T[d,j,j]))>0]
  sh.append(len(active))
  for j in active:
   for i in active:
    if i<=j:C.append((1 if i==j else np.sqrt(2))*T[d,i,j])
 return np.array(C),sh,T
from conebuild import convert
from cwcheck import pad
def solve(a,m,w,wl,seed,verbose=False):
 dim=seed['dim']
 cuts=seed['cuts']
 rows,opt,Y,off=model(a,ml=0,mb=m,Wlo=wl,W=w,H=0.,ts=[],cuts=[c/1e3 for c in cuts],KL=2)
 n=Y.shape[1]
 C,sh,T=makecone(a,m,w,Y,dim,wl);N=C.shape[1]
 # last coordinate of the conic LP is the spatial margin
 p=np.zeros(n)
 p[[15,20,21,35]]=[20,70,70,1]
 Yk=np.zeros(n)
 Yk[35]=1;Yk[EX+6]=1;Yk[34]=-a*(1-a*a);Yk[37]=-(1-a*a)*a**4
 for i,t in enumerate(T0s,38):Yk[i]=2*t-3*t*t*(3*wl-2*m*m)
 C0=[np.c_[C,np.zeros(len(C))]];rhs0=[np.zeros(len(C))]
 cones=[cl.PSDTriangleConeT(k) for k in sh]
 for e in [-1,0,1]:
  for u,v in [(1,1),(-1,-1),(1,-1),(-1,1)]:
   y=(u+v)/2;z=(u-v)/2
   d=np.zeros((6,N+1));d[0,:n]=Yk
   for i,c in enumerate(VT,66):d[0,i]=math.copysign(1,c)*(y-a**4*e)
   d[1,[33,62,64]]=np.sqrt(.5)*np.array([1,e,y]);d[2,20]=1
   d[3,[63,65]]=np.sqrt(.5)*np.array([1-e*e,z]);d[5,21]=1
   cones.append(cl.PSDTriangleConeT(3))
   C0.append(-d);rhs0.append(np.r_[-.14,np.zeros(5)])
 cb=np.hstack(rhs0);cm=sp.csc_matrix(np.vstack(C0))
 lo=np.full(N,-180.);hi=-lo
 lo[:22]=-3200;hi[:22]=3200;lo[20:32]=0;lo[20:22]=.4;lo[35:JS]=0;lo[66:n]=0
 lo[32]=-5;hi[32]=5
 for i in [22,26,27,28,31,n]:lo[i]=hi[i]=0
 for i in range(n+2,N,5):lo[i+1:i+5]=0
 bnd=sp.eye(N,N+1,format='csc')
 newrow=np.zeros(N+1);newrow[35]=1;newrow[23]=-.79787*(1+m*m/(2*w))/(8*w**1.5)
 cm=sp.vstack([cm,sp.csc_matrix(newrow[None,:])],format='csc');cb=np.r_[cb,0.]
 cm=sp.vstack([cm,bnd,-bnd],format='csc');cb=np.r_[cb,hi,-lo]

 grid=np.unique(np.r_[np.linspace(-1,1,19),-a,a])
 u,v,e=(i.ravel() for i in np.meshgrid(grid,grid,[-1,0,1]))
 p0=np.insert(np.array(seed["left"])/1e9,[74],0.);p=p0[:n].copy()
 aa,bb,loc=refine(opt,p,1)
 A=aa;B=bb
 settings=cl.DefaultSettings()
 settings.verbose=False;settings.max_threads=1;settings.max_iter=70;settings.tol_feas=2e-8;settings.tol_gap_abs=2e-8;settings.tol_gap_rel=2e-8
 best=-1e30;save=None;job=(a,m,w,wl)
 for it in range(74):
  mx=sp.hstack([-sp.csc_matrix(A[:,:n]),sp.csc_matrix((len(A),N-n)),np.ones((len(A),1))])
  M=sp.vstack([cm,mx],format='csc')
  rhs=np.r_[cb,-B]
  reg=.010*.952**it
  R=reg*np.r_[np.ones(N),0.]
  objective=np.r_[-reg*p0,-1.]
  res=cl.DefaultSolver(sp.diags(R,format='csc'),objective,M,rhs,cones+[cl.NonnegativeConeT(len(A)+2*N+1)],settings).solve()
  if str(res.status) not in ('Solved','AlmostSolved','InsufficientProgress','MaxIterations'):print(job,res.status,it,flush=True);break
  raw=np.array(res.x);p=raw[:n];margin=raw[-1]; p[24]=max(p[24],0.);p[36]=max(p[36],0.)
  if min(p[20:22])<1e-5:return
  aa,bb,loc=refine(opt,p,margin)
  if loc>best:
    best=loc;save=raw.copy()
  if verbose:print(job,it,str(res.status),round(margin,6),round(loc,6),len(A),flush=True)
  if loc>.105 or (it>23 and loc>.02 and margin-loc<.004):break
  keep=(A@np.r_[p,margin]-B < max(.15,min(1,max(0,margin)*.5+7/(1+it)))) if it>9 and len(A)>185 else np.ones(len(A),bool)
  A=np.vstack([A[keep],aa]);B=np.r_[B[keep],bb]
 out=parent/'tbE';out.mkdir(exist_ok=True)
 print('end',job,it,str(res.status),round(margin,7),round(best,7),round(loc,7),p[23].round(3),p[62:CUT].round(2),flush=True)
 (out/(str(job)+'.json')).write_text(json.dumps(dict(row=list(save),val=loc,best=best,margin=margin,D=dim,cuts=cuts)))
def seed(a,m,w,wl,l,r):
 from cwcheck import segment,restrict
 def path(x):
  n=str((x,m,w,wl))+'.json'
  for d in ['wc','coneW']:
   f=parent/d/n
   if f.exists():return convert(f)
  raise Exception(x)
 t=segment(path(l),path(r))
 z=round(a*1e4)
 return restrict(t,z,z)


def origin(a,w):
 from pcbuild import convert
 arg=(a,.2,.66,.61) if w>.61 else (a,.2,.61,.52)
 for dp in ('powerC','tb20'):
  f=parent/dp/(str(arg)+'.json')
  if f.exists() and json.loads(f.read_text())['best']>.01:return convert(f)
 from conebuild import convert
 return convert(parent/'coneW'/(str((a,.1,.61,.52) if w<=.61 else (a,.1,.642,.61))+'.json'))


def pilot(arg):
 from pcbuild import convert
 a,m,w,wl=arg
 src=parent/'tb27'/(str((a,.275,.677,.65) if w>.65 else (a,.275,.65,.61))+'.json')
 seed=convert(src)
 solve(a,m,w,wl,seed)
if __name__=='__main__':
 if len(sys.argv)>1:pilot(tuple(map(float,sys.argv[1:])))
 else:
  jobs=[(a,.3,w,wl) for a in (.61,.65,.68,.64,.6,.71) for w,wl in [(.677,.65),(.65,.61),(.677,.67),(.663,.65)]]
  with mp.Pool(1) as pl:pl.map(pilot,jobs,chunksize=1)

