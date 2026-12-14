"""Exact elementary-integral bound on balanced and unbalanced Boolean signs.
All calculations use fractions. See Ceiling.md for the analytic reduction.
"""
from fractions import Fraction as F
from math import factorial
def need(ok):
    if not ok:raise ArithmeticError()
def add(P,Q):
    out=[F()] * max(len(P),len(Q))
    for i,z in enumerate(P):out[i]+=z
    for i,z in enumerate(Q):out[i]+=z
    return out
def scale(c,P):return [c*z for z in P]
def mul(P,Q):
    out=[F()]*(len(P)+len(Q)-1)
    for i,x in enumerate(P):
        for j,y in enumerate(Q):
            out[i+j]+=x*y
    return out
def power(P,k):
    out=[1]
    for i in range(k):out=mul(out,P)
    return out
def atan(x,n):
    return sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(n))
def report(key,x):
    print(key,'<',x*10**12//1+1,'units of 1e-12')
def check():
    W=F('0.6699')
    b=F('0.2001')
    p=W/b**2
    rho=F(3,2)
    lo,hi=F('3.14159'),F('3.14160')
    need(lo<16*atan(F(1,5),10)-4*atan(F(1,239),9))
    need(hi>16*atan(F(1,5),9)-4*atan(F(1,239),10))
    need(lo>2*rho and 16<p<18)
    d=(18-p)/2
    R=[F((-1)**i,factorial(2*i)) for i in range(6)]
    # R(y) decreasing and positive on [0,rho^2].
    need(R[1]+2*R[2]*rho**2+4*R[4]*rho**6<0)
    need(sum(c*rho**(2*i) for i,c in enumerate(R))>0)
    x=add([1],scale(-1,mul(R,R)))
    poly=[F()]
    c=F(1)
    for j in range(6):
        poly=add(poly,scale(c,power(x,j)))
        c=c*(d+j)/(j+1)
    P=mul(power(R,18),poly)
    need(P[0]==1)
    raw=1/rho-sum(t*rho**(2*j-1)/(2*j-1) for j,t in enumerate(P) if j)
    central=2*b*raw/lo
    need(raw>0)
    need(p*lo**2/8>20 and F(8,3)**20>10**8)
    small=4*b/(lo**2*10**8)
    root=F('3.063')
    need(root**2*W>2*hi)
    def series(e,n=60):
        return sum(F(1,k**e) for k in range(1,n+1))+F(1,(e-1)*n**(e-1))
    sides=2*b*b*root/lo*(series(2)/lo**2+F(44,9)*series(4)/(lo**4*p))
    total=central+small+sides
    for tag,t in (('central',central),('small',small),('sides',sides),('total',total)):
        report(tag,t)
    need(total<F('0.6697')<W)
    print('PASS if m <=',b,'then w <',W)
if __name__=='__main__':check()
