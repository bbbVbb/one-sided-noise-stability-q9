"""Rational row regression and independent Sturm tests for powerC.
Run using python -B center/powerCTests.py. No numerical packages are used.
"""
from pathlib import Path
from fractions import Fraction as F
from random import Random
import sys, json
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from center import powerC as pc
from center.SpatialTests import rows as base_rows, need, ch, evbern, evalpoly

def direct(a,K,wl,wh,mh,p,cuts,u,v,e,L,je,jo,b1,b2):
    # Input rows, no collection in L or j.
    x=base_rows(a,K,wl,mh,p[:40]+p[74:],cuts,u,v,e,L,je,jo,b1,b2)
    o=1-e*e
    r=a*a
    s=1-r
    y,z=(u+v)/2,(u-v)/2
    U=3*wl-2*mh*mh
    for h,t in zip(p[40:46],(600,850,1000,1250,1500,2000)):
        t=F(t,1000)
        x+=h*((2*t-3*t*t*U)*L**4-2*t*o*L**3)
    for q,h,h1 in zip(p[46:53],(o*y,e*z,o*je,e*jo,y*z,z*je,y*jo),
                      (r,a,s*r,0,r*a,s*r*a,0)):
        x+=q*(L*h-h1*e*L*L)
    for q,h in zip(p[53:66],(e*e,o,e*y,o*z,y*y,z*z,L*L,L*o,e,e*je,o*jo,y*je,z*jo)):
        x+=q*L*L*h
    for q,t in zip(p[66:74],(-1,1,-3,3,-8,8,-24,24)):
        x+=(q if t>0 else -q)*(L**4*(y-r*r*e)-r*s*(3*(wh+wl)-4*mh*mh)*e*L**2)
    return x

def reconstructed(PC,ZC,d,x,cuts,u,v,e,L,je,jo,b1,b2):
    o=1-e*e
    y,z=(u+v)/2,(u-v)/2
    pieces=[pc.poly(cuts,h,d,PC,ZC) for h in (u,v)]
    raw=[]
    for i,p in enumerate(PC):
        val=p[40]+p[0]+p[2]*e+p[8]*e*e+(p[4]-p[5])*u*v/2+p[6]*e*y+p[7]*o*z
        val+=(p[41]+p[-11]-e*p[-19]+p[-20]*y)*L**4+((p[42]+p[-10])*o+p[34]*z)*L**3
        val+=L*L*(p[15]+p[30]*e*e-(p[43]+p[-1]+p[-18])*e+(p[19]-p[44])*y)
        val+=L*L*(p[-17]*e*e+p[-16]*o+p[-15]*e*y+p[-14]*o*z+p[-13]*y*y+p[-12]*z*z+p[-9]*e)
        val+=L*(p[16]*o+p[17]*z+(p[24]+p[-4])*y*z+p[-8]*o*y+p[-7]*e*z)+p[23]*abs(L)
        val+=je*(p[3]+p[11]*e+p[9]*y+((p[-3]-p[36])*z+p[-6]*o)*L+(p[33]+p[-24]*e+p[-22]*y)*L*L)
        val+=jo*(p[12]*o+p[10]*z+(p[18]+p[-5]*e+(p[-2]+p[36])*y)*L+(p[-23]*o+p[-21]*z)*L*L)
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
    a,b,l,r,wh,wl,mh,cuts,ticks=pc.prepare(t)
    d,P,Z=pc.time_controls(a,b,l,r,wh,wl,mh,cuts,ticks)
    rng=Random(seed)
    ka,kb=(pc.sqrtup(h*h*wh/(1-h*h)) for h in (a,b))
    vals=[F(-1),F(0),F(1)]+cuts
    for i in range(n):
        x=F(i,n-1)
        u=rng.choice(vals) if i%3==0 else F(rng.randrange(-1000,1001),1000)
        v=rng.choice(vals) if i%4==0 else F(rng.randrange(-1000,1001),1000)
        args=[u,v,i%3-1,*(F(rng.randrange(-101,102),15) for _ in range(3)),
              F(rng.randrange(21),20),F(rng.randrange(21),20)]
        exact=direct(ch(a,b,x),ch(ka,kb,x),wl,wh,mh,[ch(A,B,x) for A,B in zip(l,r)],cuts,*args)
        got=reconstructed(P,Z,d,x,cuts,*args)
        need(exact==got,seed,i,exact-got)
    print('ROW PASS',seed,n,flush=True)

def changes(coefs):
    a=[x>0 for x in coefs if x]
    return sum(x!=y for x,y in zip(a,a[1:]))

def roots(a,b,c,d,e):
    # Independent exact Euclidean algorithm, descending coefficients.
    seq=[[F(x) for x in (a,b,c,d,e)],[F(x) for x in (4*a,3*b,2*c,d)]]
    while len(seq[-1])>1:
        p,q=seq[-2].copy(),seq[-1]
        while len(p)>=len(q):
            t=p[0]/q[0]
            for i,y in enumerate(q):p[i]-=t*y
            while p and not p[0]:p.pop(0)
        if not p:return None
        seq.append([-x for x in p])
    return changes([p[-1] for p in seq])-changes([p[0] for p in seq])

def sturm(n=6000):
    rng=Random(6449)
    count=0
    for j in range(n):
        a,e=rng.randrange(1,10),rng.randrange(1,10)
        b,c,d=[rng.randrange(-25,26) for _ in range(3)]
        if j%4==1:d=0
        t=rng.randrange(11)
        m=roots(a,b,c,d+t,e)
        k=roots(a,-b,c,-d+t,e)
        if m is None or k is None:continue
        need(not pc.ray(a,b,c,d+t,e) or m==0)
        need(not pc.quartic(a,b,c,d,e,t) or m+k==0)
        count+=1
    need(not pc.quartic(1,-2000,0,0,1,1))
    need(not pc.quartic(1,2000,0,0,1,1))
    need(pc.quartic(1,0,0,1,0,1))
    need(not pc.quartic(1,0,0,2,0,1))
    print('STURM PASS',count,flush=True)

def example():
    g=Random(6623)
    def multipliers():
        return [0 if i in [22,26,27,28,31] else g.randint(
                -1000000000 if i<20 or i in [32,33,34] or 46<=i<66 else 1, 1000000000)
                for i in range(79)]
    return dict(lo=4900,hi=7700,ml=0,mh=1540,wl=5900,wh=6600,
                cuts=[-800,-250,0,100,999],left=multipliers(),right=multipliers())
def smoke():
    t=example()
    for row in (t['left'],t['right']):
        row[0]=100000*10**9
        row[20]=row[21]=row[35]=1000*10**9
        row[78]=1
    need(pc.audit(t,F(1),0)[2]==1)
    for i in [22,23,26,27,28,31,66,73,74]:
        bad=t['left'].copy()
        bad[i]=-1
        try:pc.prepare({**t,'left':bad})
        except ValueError:continue
        raise AssertionError(('bad sign',i))
    print('SYNTHETIC PASS')
if __name__=='__main__':
    compare(example(),112,81)
    for path in sys.argv[1:]:
        compare(json.loads(Path(path).read_text(encoding='utf-8-sig')),128,21)
    sturm()
    smoke()

