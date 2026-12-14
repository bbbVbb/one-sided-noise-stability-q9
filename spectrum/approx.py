"""Rational error enclosures for 256*((1+h)/2)^beta minus P(h).

P coefficients are ascending in units 10^-10. Error bounds are with
respect to h, not x=(1+h)/2. No dependence on any interpolator.
"""
from fractions import Fraction as Q
from math import comb, lcm
from functools import lru_cache

UNIT=10**10

def require(ok,msg):
    if not ok:
        raise ValueError(msg)

def falling(z,k):
    y=1
    for i in range(k):
        y*=z-i
    return y

@lru_cache(256)
def controls(theta,N,p):
    # Upper partial sum T_N=1 - sum_{j=1}^N c_j (1-x)^j.
    # Lower bound T_N - rest*(1-x)^(N+1).
    # Common multiplier x^p and degree n=p+N+1.
    co=[Q(1)]
    rem=Q(1)
    for j in range(1,N+1):
        z=theta*rem/j
        co.append(-z)
        rem-=z
    n=p+N+1
    div=lcm(rem.denominator,*(x.denominator for x in co))
    A=[int(x*div) for x in co]
    top=[]
    for i in range(n+1):
        if i<p:
            top.append(Q(0))
        else:
            total=sum(h*comb(n-p-j,i-p) for j,h in enumerate(A))
            top.append(Q(total,div*comb(n,i)))
    low=top[:]
    if theta:
        low[p]-=rem/comb(n,p)
    return tuple(low),tuple(top)

def transformed(poly,order):
    # d^r P/dh^r at h=2*x-1, in the ordinary x basis.
    q=[poly[j]*falling(j,order) for j in range(order,10)]
    return [2**k*sum(comb(j,k)*q[j]*(-1)**(j-k) for j in range(k,len(q)))
            for k in range(len(q))]

def split(p):
    n=len(p)-1
    left,right=[],[]
    for step in range(n+1):
        left.append(p[0]<<(n-step))
        right.append(p[-1]<<(n-step))
        p=[x+y for x,y in zip(p,p[1:])]
    return left,right[::-1]

def lower(p,depth):
    # Integer de Casteljau halves for sharper extremum enclosure.
    if depth==0 or min(p)==min(p[0],p[-1]):
        return Q(min(p))
    return min(lower(t,depth-1) for t in split(p))/(1<<(len(p)-1))

def interval(poly,beta,order=0,N=96,depth=3):
    require(type(beta) in (int,Q) and 8<=beta<=9,"rational 8<=beta<=9")
    require(len(poly)==10 and all(type(z) is int for z in poly),"integer polynomial")
    require(type(order) is int and 0<=order<=8,"derivative order")
    require(type(N) is int and N>=1 and type(depth) is int and depth>=0,"degrees")
    p=8-order
    n=p+N+1
    factor=Q(256,2**order)*falling(beta,order)
    lo,hi=controls(Q(beta)-8,N,p)
    coeff=transformed(poly,order)
    base=[Q(u,UNIT*comb(n,j)) for j,u in enumerate(coeff)]
    ys=[sum(c*comb(i,j) for j,c in enumerate(base)) for i in range(n+1)]
    l=[x*factor-z for x,z in zip(lo,ys)]
    h=[x*factor-z for x,z in zip(hi,ys)]
    d=lcm(*(x.denominator for x in l+h))
    return (lower([int(x*d) for x in l],depth)/d,
            -lower([int(-x*d) for x in h],depth)/d)

def ceil(x,unit=10**14):
    return Q(-((-x*unit)//1),unit)

def pair(poly,beta,N=96,depth=3):
    return tuple((-ceil(-l),ceil(h)) for l,h in
                 (interval(poly,beta,j,N,depth) for j in (0,1)))

def allowance(t,beta,N=96,depth=3):
    """Loss from polynomial to the true beta objective, in D=128 Delta units.
    Valid for D - (a*s/4) lambda32 * D' at arbitrary a in the table.
    """
    (l,h),(u,v)=pair(t["poly"],beta,N,depth)
    a,b=Q(t["lo"],10000),Q(t["hi"],10000)
    require(0<=a<=b<=1,"correlation")
    # a(2-a^2) has its only interior maximum at sqrt(2/3).
    peak=b*(2-b*b) if 3*b*b<=2 else (a*(2-a*a) if 3*a*a>=2 else Q(10887,10000))
    lam=Q(max(abs(t[key][32]) for key in ("left","right")),10**9)
    return ceil((h-l)/2+lam*peak*(v-u)/16)

if __name__=="__main__":
    from pathlib import Path
    import json,sys
    if len(sys.argv)>2:
        beta=Q(sys.argv[1])
        for f in sys.argv[2:]:
            t=json.loads(Path(f).read_text(encoding='utf-8-sig'))
            print(f,beta,pair(t["poly"],beta),allowance(t,beta))
    else:
        for b in (8,9):
            p=[256*UNIT*comb(b,j)//(2**b) for j in range(10)]
            for j in range(3):
                require(interval(p,b,j)==(0,0),("exact exponent",b,j))
        for b in (Q(81,10),Q(167,20),Q(17,2),Q(44,5)):
            p=[0]*10
            l,h=interval(p,b,0)
            require(l==0 and h==256,("range",b))
            l,h=interval(p,b,1)
            require(l==0 and h==128*b,("derivative",b))
        print("PASS")
