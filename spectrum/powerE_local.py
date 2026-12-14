"""Optional sharpened finite charge for powerE. See PowerE.md.
Call spectrum.powerE_local.upper(t), with the same table as powerE.upper(t).
"""
from .powerE import BASE, UNIT, Q, up, need, finite, tail, validate

def shift(row,unit,du,dw,first):
    """Return a certified nonnegative shift for one finite matrix."""
    a,b,c,u,v,w=row
    # Round full cross terms down. Two incident half-errors per
    # coordinate are paid for by one extra diagonal unit.
    a,u,w=up(a,unit)+1,up(u,unit)+1,up(w,unit)+1
    b,c,v=b//unit,c//unit,v//unit
    if first:b=u=v=0
    def good(y):
        # Twice the matrix, scaling x,z by BASE to retain integer tests.
        r=2*(y-a)
        x=2*(y*du-u*BASE)
        z=2*(y*dw-w*BASE)
        if min(r,x,z)<0:return False
        if r*x<bb or r*z<cc or x*z<vv:return False
        return r*(x*z-vv)>=x*cc+z*bb+det
    bb=b*b*BASE
    cc=c*c*BASE
    vv=v*v*BASE*BASE
    det=2*b*c*v*BASE*BASE
    low=max(0,a,up(u*BASE,du),up(w*BASE,dw))
    if good(low):return low
    high=max(10**10,low*2)
    while not good(high):high*=16
    while high-low>10**7:
        m=(low+high)//2
        if good(m):high=m
        else:low=m
    return high

def finite_local(t,n,record=None):
    D=t['dim']
    w=t['wh']
    fees=[0]*(D+2)
    maxcost=0
    def layer(d,scale,row):
        nonlocal maxcost
        need(scale%UNIT==0)
        fees[d]=shift(row,scale//UNIT,d*w,(d+1)*w,d==1)
        if record is not None:record(d,scale,row,fees[d])
        if d==D:
            first=fees[1]+fees[2]
            other=max(fees[i-1]+fees[i]+fees[i+1] for i in range(2,D+1))
            # The coefficient of mu_{D+1} is just fees[D], bounded by other.
            z=w if first>=other else t['wl']
            maxcost=max(maxcost,z*first+(BASE-z)*other)
    prior,tangent,lim=finite(t,n,layer)
    return min(prior,Q(maxcost,BASE*UNIT)),tangent,lim

def compute(t):
    n=validate(t)
    f,tangent,lim=finite_local(t,n)
    tailfee,K,eta,rho=tail(t,n,lim)
    total=f+tangent+tailfee
    return Q(up(total.numerator*10**12,total.denominator),10**12),f,tangent,tailfee,K,eta,rho

def upper(t):return compute(t)[0]

