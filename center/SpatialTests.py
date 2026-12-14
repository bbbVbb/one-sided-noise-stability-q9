"""Independent row, polynomial, budget and rejection tests of Spatial.py.
Run python -B center/SpatialTests.py. Sample timings use one thread.
These regression checks do not replace the proof in Spatial.md.
"""
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from math import comb,isqrt
from random import Random
from time import perf_counter
import json,sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from center import Spatial as sp

def need(x,*args):
    if not x: raise ArithmeticError(*args)
def ch(a,b,x):
    return a*(1-x)+b*x
def evalpoly(cs,x):
    return sum(z*x**i for i,z in enumerate(cs))
def evbern(cs,x):
    m=len(cs)-1
    return sum(v*comb(m,i)*x**i*(1-x)**(m-i) for i,v in enumerate(cs))

def rows(a,K,wl,mh,p,cuts,u,v,e,L,je,jo,b1,b2):
    # Direct evaluation of the input equations, without collecting powers.
    o=1-e*e
    y,z=(u+v)/2,(u-v)/2
    s=1-a*a
    r=a*a
    H1=1-u*u-b1*b1
    H2=1-v*v-b2*b2
    A=[1,y,e,je,y*y,z*z,e*y,o*z,e*e,je*y,jo*z,je*e,jo*o,(H1+H2)/2,
       r*(u*H1+v*H2)+(1+r)*(u**3+v**3)/2+((je+jo)*u**2+(je-jo)*v**2)/2,
       L*L,L*o,L*z,L*jo,L*L*(y-r*e),je*je,jo*jo]
    q=3*r*(u*u*H1+v*v*H2)/2-3*r*(u*u+v*v)/2+(1+2*r)*(u**4+v**4)/2+((je+jo)*u**3+(je-jo)*v**3)/2
    A.extend([q,abs(L),y*z*L-K*((1+u)*b1+(1+v)*b2)/2,
              0,0,0,0,0,e*e*L*L,q,((1+u)**8*(s*u+je+jo)+(1+v)**8*(s*v+je-jo))/2,
              L*L*(je-s*y),L**3*(z-a**3*o-a*s*L),L**4,
              L*(y*jo-z*je)-K*s*((1+v)*b1+(1+u)*b2)/2,q-s*r*r*L**4])
    for t in [F(1,5),F(2,5)]:
        A.append((2*t-3*t*t*(3*wl-2*mh*mh))*L**4-2*t*o*L**3)
    for c in cuts:
        eta=1 if c>=0 else -1
        du=max(0,eta*(u-c))
        dv=max(0,eta*(v-c))
        A.append((eta*((s*u+je+jo)*du**2+(s*v+je-jo)*dv**2)/2-r*(du*b1*b1+dv*b2*b2))/(1-abs(c))**2)
    need(len(A)==len(p))
    return ((1+a)**9+(1-a)**9-(1+u)**9-(1+v)**9)/4+7*y+sum(x*w for x,w in zip(A,p))

def reconstructed(PC,ZC,d,x,cuts,u,v,e,L,je,jo,b1,b2):
    # Rebuild the unrounded continuous polynomial from the verifier's controls.
    o=1-e*e
    y,z=(u+v)/2,(u-v)/2
    pieces=[sp.poly(cuts,h,d,PC,ZC) for h in (u,v)]
    raw=[]
    for i,p in enumerate(PC):
        val=p[40]+p[0]+p[2]*e+p[8]*e*e+(p[4]-p[5])*u*v/2+p[6]*e*y+p[7]*o*z
        val+=p[41]*L**4+(p[42]*o+p[34]*z)*L**3
        val+=L*L*(p[15]+p[30]*e*e-p[43]*e+(p[19]-p[44])*y)
        val+=L*(p[16]*o+p[17]*z+p[24]*y*z)
        val+=je*(p[3]+p[11]*e+p[9]*y-p[36]*z*L+p[33]*L*L)+jo*(p[12]*o+p[10]*z+(p[18]+p[36]*y)*L)
        val+=p[20]*je*je+p[21]*jo*jo
        for (ar,_),h,sg in zip(pieces,(u,v),(1,-1)):
            C,J=ar[i]
            val+=evalpoly(C,h)+evalpoly(J,h)*(je+sg*jo)
        raw.append(val)
    bid=[]
    for i in range(8):
        val=F(0)
        for (_,ar),h,h2,t in zip(pieces,(u,v),(v,u),(b1,b2)):
            z0,z1,z2,m,n=ar[i]
            val+=evalpoly((z0,z1,z2),h)*t*t+(m*(1+h)+n*(1+h2))*t
        bid.append(val)
    return (evbern(raw,x)-evbern(bid,x)/2)/d

def compare(t,seed,n):
    a,b,l,r,wh,wl,mh,cuts=sp.prepare(t)
    d,P,Z=sp.time_controls(a,b,l,r,wh,wl,mh,cuts)
    rng=Random(seed)
    ka,kb=(sp.sqrtup(h*h*wh/(1-h*h)) for h in (a,b))
    vals=[F(-1),F(0),F(1)]+cuts
    for i in range(n):
        x=F(i, n-1)
        u=rng.choice(vals) if i%3==0 else F(rng.randrange(-1000,1001),1000)
        v=rng.choice(vals) if i%4==0 else F(rng.randrange(-1000,1001),1000)
        args=[u,v,rng.randrange(-1,2),*(F(rng.randrange(-101,102),15) for _ in range(3)),
              F(rng.randrange(21),20),F(rng.randrange(21),20)]
        exact=rows(ch(a,b,x),ch(ka,kb,x),wl,mh,[ch(A,B,x) for A,B in zip(l,r)],cuts,*args)
        got=reconstructed(P,Z,d,x,cuts,*args)
        need(exact==got,seed,i,exact-got)
    print('ROW PASS',seed,n,flush=True)


def check_budget(t):
    # Re-evaluate budgets at exact rational coordinates. Independently
    # reconstruct Z,N from the inputs, including the opposite endpoint.
    a,b,L,R,wh,wl,mh,cuts=sp.prepare(t)
    d,P,Z=sp.time_controls(a,b,L,R,wh,wl,mh,cuts)
    source=sp.cap_source(a,b)
    ka,kb=(sp.sqrtup(h*h*wh/(1-h*h)) for h in (a,b))
    points=[F(0),F(1,3),F(1)]
    limits=sorted(set([-1000,0,1000]+t['cuts']))
    count=0
    for k,(l,h) in enumerate(zip(limits,limits[1:])):
        seg=(l,h,1000,k)
        _,zz=sp.poly(cuts,F(l+h,2000),d,P,Z)
        caps=source(seg)
        controls=sp.make_budget(caps,zz,seg,d)
        need(len(controls)==8 and all(len(row)==8 for row in controls))
        ul=sp.budget(controls,(-7,8))
        ur=sp.budget(controls,(6,7))
        need(len(ul)==len(ur)==9 and all(len(row)==10 for row in ul+ur))
        for x in points:
            rho=ch(a,b,x)
            K=ch(ka,kb,x)
            need(K*K*(1-rho*rho)>=wh*rho*rho)
            p=[ch(A,B,x) for A,B in zip(L,R)]
            for y in points:
                u=ch(F(l,1000),F(h,1000),y)
                cap=min(ch(evbern(left,y),evbern(right,y),x)/sp.S for left,right in caps)
                need(cap>=0)
                bmax=F(isqrt((cap*10**28)//1),10**14)
                costL=evbern([evbern(row,y) for row in ul],x)/sp.S
                costR=evbern([evbern(row,y) for row in ur],x)/sp.S
                z=p[13]+2*rho*rho*p[14]*u+3*rho*rho*p[37]*u*u
                for c,v in zip(cuts,p[40:]):
                    z+=2*rho*rho*v*max(0,u-c if c>=0 else c-u)/(1-abs(c))**2
                for d0 in points:
                    v=ch(F(-7,8),F(6,7),d0)
                    n=K*(p[24]*(1+u)+(1-rho*rho)*p[36]*(1+v))
                    budget=ch(costL,costR,d0)
                    values=[0,bmax]
                    if z<0: values.append(min(bmax,-n/(2*z)))
                    for trial in values:
                        need(z*trial*trial+n*trial<=budget,'budget',x,y,d0,trial)
                    count+=1
    print('BUDGET PASS',t['lo'],t['hi'],count,flush=True)

def synthetic():
    p=[0]*40
    p[0]=300*10**9
    p[20]=p[21]=p[35]=10**9
    t=dict(lo=1900,hi=9999,ml=0,mh=7200,wl=0,wh=7500,left=p,right=p,cuts=[])
    need(sp.verify(t,F(1)))
    need(sp.verify({**t,'lo':9999},F(1)))
    need(not sp.verify({**t,'lo':9999},F(10**6)))
    q=p.copy()
    q[0]=0
    try:sp.verify({**t,'lo':9999,'right':q},F(1))
    except ValueError:pass
    else:raise ArithmeticError('inconsistent degenerate table accepted')
    print('EDGE CASES PASS',flush=True)

def tests():
    h=sha256(Path(sp.__file__).read_bytes()).hexdigest()
    print('Spatial.py',h,flush=True)
    need(h.upper()=='3158ABFDB1A6D8A61BEAC5F42F85182456181AC680330E0597408500ABDDD3CB')
    examples=[json.loads((root/'center'/f'Sample{j}.json').read_text(encoding='utf-8-sig')) for j in ('1','2','3')]
    for i,t in enumerate(examples):
        compare(t,100+i,21)
    # Synthetic case covers negative, zero and positive hinges, all row signs.
    t=dict(examples[0])
    t['cuts']=[-900,-333,-1,0,14,395,999]
    rng=Random(104)
    for k in ('left','right'):
        t[k]=[(rng.choice([-1,1]) if i<20 or i in (32,33,34) else 1)*
              (0 if i in (22,23,26,27,28,31) else rng.randrange(1,10**10))
              for i in range(40+len(t['cuts']))]
    t.update(lo=1900,hi=9999,mh=7200)
    compare(t,104,31)
    check_budget(t)
    check_budget({**t,'lo':4000})
    synthetic()
    # All bivariate controls are obtained from exact monomial polarization.
    for n,m in [(9,9),(7,2)]:
        for l,h,q in [(-1000,-802,1000),(3,37,1000),(1,1000,1000)]:
            den,co=sp.powers(l,h,q,n,m)
            for t in [F(0),F(1,5),F(5,7),F(1)]:
                for i,cs in enumerate(zip(*co)):
                    need(evbern(cs,t)/den==(ch(l,h,t)/q)**i)
    print('POLARIZATION PASS',flush=True)
    # Deliberately false threshold, and malformed input.
    need(not sp.verify(examples[0],F(10**7)))
    bad={**examples[0],'left':examples[0]['left'][:]}
    bad['left'][36]=-1
    try:sp.verify(bad,F(0))
    except ValueError:pass
    else:raise ArithmeticError('bad sign accepted')
    print('REJECTION PASS',flush=True)
    # If any quartic accepted below, no rational witness may have negative value.
    for _ in range(5000):
        p=[rng.randrange(1,21)]+[rng.randrange(-20,21) for _ in range(4)]
        if sp.quartic(*p):
            for j in range(-40,41):
                A,B,C,D,E=p
                need(A*j**4+B*j**3*4+C*j*j*16+D*j*64+E*256>=0)
    print('QUARTIC SMOKE PASS',flush=True)
    for i,t in enumerate(examples):
        threshold=F(1,100)
        start=perf_counter()
        result=sp.audit(t,threshold,splits=0)
        print('SAMPLE',i+1,'spatial threshold',threshold,'PASS',result,'seconds',round(perf_counter()-start,3),flush=True)
if __name__=='__main__':tests()

