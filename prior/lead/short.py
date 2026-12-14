"""Check a real three-input counterexample above nine. Standard library only."""
from fractions import Fraction as F
from math import isqrt, prod

b=F("9.861349946653405")
p=F("0.2506497395")
assert 0<p<F(1,2) and 9<b<10
S=10**36
bits=96
k=((b-9)*(1<<bits))//1
assert k< (b-9)*(1<<bits)<k+1

def bounds(x):
    # x lies strictly between 0 and 1. Larger exponent gives a lower value.
    assert 0<x<1
    left=(S*x)//1
    right=left+1
    lo=hi=x**9
    for j in range(bits-1,-1,-1):
        left=isqrt(left*S)
        right=isqrt(right*S)+1
        if ((k+1)>>j)&1:lo*=F(left,S)
        if (k>>j)&1:hi*=F(right,S)
    return lo,hi

win=[i for i in range(8) if i.bit_count()>=2]
assert len(win)==4
def posterior(x):
    return sum(prod(p if (x^y)&(1<<j) else 1-p for j in range(3)) for y in win)
u=list(map(posterior,range(8)))
assert sum(u)==4
gap=sum(bounds(x)[0] for x in u)/8-sum(bounds(x)[1] for x in [p,1-p])/2
assert gap>F(5,10**19)
print("PASS 3-bit majority at",b,p,"surplus > 5/10^19")
print("lower bound rounded down in units 10^-26:",(gap*10**26)//1)
