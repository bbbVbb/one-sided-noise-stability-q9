"""Rational interval certificate, bias a in [2/5,1], z in [0,1]."""
from math import isqrt
from fractions import Fraction as F
def check(l,h,u,v,d=0):
    c=h+F(3,4)
    B=10**10
    w=min(v,max(u,F(1,2)))
    s=w*(1-w)
    root=1-4*(1-F(1,4)/(1+h))*s
    assert root>0
    lower=isqrt(int(root*B*B))
    t=2*c*(1-l)*s
    upper=1+isqrt(int(t*B*B))
    gap=2*(l+(1-l)*u)-h*(1-F(lower,B))-c*v-F(upper,B)
    if gap>0:return 1,d
    if d>24:raise ArithmeticError((l,h,u,v,float(gap)))
    if h-l>=v-u:
        a=check(l,(l+h)/2,u,v,d+1)
        b=check((l+h)/2,h,u,v,d+1)
    else:
        a=check(l,h,u,(u+v)/2,d+1)
        b=check(l,h,(u+v)/2,v,d+1)
    return a[0]+b[0],max(a[1],b[1])
if __name__=='__main__':
    print('positive on [2/5,1] x [0,1], leaves and max depth',check(F(2,5),F(1),F(0),F(1)))

