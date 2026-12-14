"""Two-center Taylor combination for all stationary points of D9."""
from verify4 import check,read,kappa,F,here,transfer4
from ode import third
import sys,hashlib
if not __debug__:raise RuntimeError("Disable -O")
wl,wh=F('.52'),F('.61')
from ode import magnitudes,rootupper
def minus_third(u,wl,wh):
    # Lower D''' by -M using a weighted bound on positive cubic terms.
    x,y=magnitudes(u)
    k=3
    while u*(k+1)>k-2:k+=1
    z=k*(k-1)*(k-2)*u**(k-3)
    j=2
    while u*u*(j+1)**3>j**3:j+=1
    Q=j**3*u**(2*j-2)
    U=max(w+(1-w)*x*x for w in (wl,wh))
    G=max(w+(1-w)*Q for w in (wl,wh))
    C5=F(12,7)**6*F(2,7)
    C6sq=F(13,7)**13/7
    cub=12*u*C5*U/(1-u*u)+2*rootupper(C6sq*U*G/(1-u*u))
    M=252*cub+13824*y*rootupper(U*(1-wl))+576*z*rootupper(1-wl)
    return min(third(u,wl,wh),M)
def bridge(l,r,goal=F('.01'),steps=192):
    a,k,b=l
    z,q,c=r
    d=z-a
    assert 0<d<=q and k>0
    panels=12
    assert steps%panels==0
    m=[minus_third(a+d*F(i+1,panels),wl,wh) for i in range(panels)]
    def integ(p,sg,u):return d*d*u*u*(p/2+sg*u*d/6)
    def accum(vals,p,sg):
        ans=[F(0)]
        for i in range(steps):
            ans.append(ans[-1]+vals[i*panels//steps]*(integ(p,sg,F(i+1,steps))-integ(p,sg,F(i,steps))))
        return ans
    L=accum(m,k,1)
    R=accum(m[::-1],q,-1)
    def left(u):return (1-u)*(q-(1-u)*d/2)
    def right(u):return u*(k+u*d/2)
    def e0(u):return L[int(u*steps)]
    def e1(u):return R[steps-int(u*steps)]
    def lower(x,y):
        v=b-goal-e0(y)
        w=c-goal-e1(x)
        return min(left(x)*v,left(y)*v)+min(right(x)*w,right(y)*w)
    return min(lower(F(i,steps),F(i+1,steps)) for i in range(steps))
def table(i,key,bl,bh,sha,spatial=False):
    lb=check(key,bl,bh,spatial=spatial,digest=sha,details=True)
    tab,data=read(here/(key+'.json'))
    assert (data['a'],data['m'],data['w'],data['wh'])==(i,300,520,610)
    return (F(i,1000),kappa(tab),lb)
def run(rows,spatial):
    pts=[table(*v,spatial) for v in rows]
    assert pts[0][0]<=F('.88') and pts[-1][0]<=F('.945')
    for l,r in zip(pts,pts[1:]):
        lb=bridge(l,r)
        print('bridge',l[0],r[0],'>=',float(lb),flush=True)
        assert lb>0
    a,k,b=pts[-1]
    t=b-transfer4(a,a,F('.945'),wl,wh,k,minimum=False)
    print('final one-sided extension',float(t))
    assert t>F('.01')
    print("PASS strict spatial endpoints, W and a" if spatial else "PASS W and a assuming spatial bounds")
if __name__=='__main__':
    from LT import rows
    run(rows,'--space' in sys.argv)

