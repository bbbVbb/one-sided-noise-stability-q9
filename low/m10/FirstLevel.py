"""Rational numerical constants and corollaries for FirstLevel.md."""
from fractions import Fraction as Q
from math import factorial
def ensure(x):
    if not x:raise ArithmeticError('inconsistent bound')
def atan_terms(m,n):
    return sum(Q((-1)**j,(2*j+1)*m**(2*j+1)) for j in range(n))
lo=Q("3.14159"); hi=Q("3.14160")
ensure(lo<16*atan_terms(5,8)-4*atan_terms(239,3))
ensure(hi>16*atan_terms(5,9)-4*atan_terms(239,4))
ensure(Q(".798")**2*lo>2 and Q("1.254")**2>hi/2)
ensure(Q(".858")**2*sum(Q(1,factorial(i)) for i in range(8))>2)
ensure(Q("1.773")**2>hi)
z3=sum(Q(1,i**3) for i in range(1,9))+Q(1,128)
ensure(z3<Q("1.21"))
ensure(2*z3/lo**3<Q(".08"))
ensure((14*z3-8)/lo**3<Q(".08")+Q(".09")*lo**2/4)
def decay(v):
    return 1/sum(v**j/factorial(j) for j in range(24))
def bound(m):
    y=Q("1.254")*m
    main=Q(1,4)+y*y/8
    tail=Q(".798")*y*decay(1/(2*y*y))
    small=2/lo**2*decay(lo**2/(16*y*y))
    large=Q("1.773")*y*(Q(".08")+Q(".18")*y*y)
    return main+tail+Q(".798")*Q(".858")*(small+large)
def ceil(x):
    return -(-x.numerator//x.denominator)
if __name__=='__main__':
    for num in (25,50,75,100,125,150,175,200,225,250,275,300,320,350):
        m=Q(num,1000)
        coef=ceil(2000*bound(m))
        w=2/lo+Q(coef,1000)*m*m
        print(num,coef,ceil(10**6*w))
    ensure(2*bound(Q('.1'))<Q('.53'))
    ensure(2*bound(Q('.2'))<Q('.58'))
    ensure(2*bound(Q('.25'))<Q('.62'))
    ensure(bound(Q('.14')/Q('1.254'))<Q('.270'))
    ensure(Q('.797886')**2*lo>2)
    ensure(bound(Q('.278')/Q('1.254'))<Q('.292'))
    print('all rational checks passed')


