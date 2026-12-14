"""Exact polynomial arithmetic and sign test adapted from HighEightCheck."""
from fractions import Fraction as Q
from math import factorial, comb, lcm
from functools import lru_cache

def require(ok,*args):
    if not ok:
        raise ValueError(*args)

def add(*ps):
    return [sum(p[j] for p in ps if j<len(p)) for j in range(max(map(len,ps)))]

def mul(*ps):
    r=[Q(1)]
    for p in ps:
        if isinstance(p,(int,Q)):
            r=[u*p for u in r]
        else:
            b=[Q(0)]*(len(r)+len(p)-1)
            for j,u in enumerate(r):
                for k,v in enumerate(p):
                    b[j+k]+=u*v
            r=b
    return r

def mon(n,coef=1):
    return [Q(0)]*n+[Q(coef)]

@lru_cache(None)
def binoms(n):
    return [[comb(j,i) for i in range(j+1)] for j in range(n+1)]

def controls(p,l,u):
    n=len(p)-1
    choose=binoms(n)
    D=lcm(*[t.denominator for t in p])
    E=l.denominator if u is None else lcm(l.denominator,u.denominator)
    L=int(l*E)
    # Coefficients of D E^n p(l+t/E).
    c=[0]*(n+1)
    for j,v in enumerate(p):
        h=int(D*v)*E**(n-j)
        for i in range(j,-1,-1):
            c[i]+=h*choose[j][i]
            h*=L
    if u is None:
        return c
    # Substitute t = (u-l) E v/(1+v) and clear (1+v)^n.
    K=int((u-l)*E)
    d=[0]*(n+1)
    for i,w in enumerate(c):
        h=w*K**i
        for j in range(n-i+1):
            d[i+j]+=h*choose[n-i][j]
    return d

def proof(p,l,u,depth=0):
    c=controls(p,l,u)
    if min(c)>=0:
        return 1
    require(depth<26 and u is not None and c[0]>=0 and c[-1]>=0,'sign undecided',l,u)
    m=(l+u)/2
    return proof(p,l,m,depth+1)+proof(p,m,u,depth+1)

