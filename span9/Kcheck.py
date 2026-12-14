"""Two-center Taylor combination for all stationary points of D9."""
from verify4 import check,read,kappa,F,here,transfer4
from ode import third
import sys,hashlib
if not __debug__:raise RuntimeError("Disable -O")
wl,wh=F('.61'),F('.677')
def bridge(l,r,goal=F('.01'),steps=96):
    a,k,b=l
    z,q,c=r
    d=z-a
    assert 0<d<=q and k>0
    M=third(z,wl,wh)
    def left(u):return (1-u)*(q-(1-u)*d/2)
    def right(u):return u*(k+u*d/2)
    def e0(u):return M*d*d*u*u*(k/2+u*d/6)
    def e1(u):return M*d*d*(1-u)**2*(q/2-(1-u)*d/6)
    def lower(x,y):
        v=b-goal-e0(y)
        w=c-goal-e1(x)
        return min(left(x)*v,left(y)*v)+min(right(x)*w,right(y)*w)
    return min(lower(F(i,steps),F(i+1,steps)) for i in range(steps))
def table(i,bl,bh,sha,spatial=False):
    key=f'K_{i}_300_610_677'
    lb=check(key,bl,bh,spatial=spatial,digest=sha,details=True)
    tab,data=read(here/(key+'.json'))
    assert (data['a'],data['m'],data['w'],data['wh'])==(i,300,610,677)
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
    from KT import rows
    run(rows,'--space' in sys.argv)

