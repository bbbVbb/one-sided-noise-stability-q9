"""Exhaust all balanced four-bit indicators and prove the order-9 quantitative
inequality on [0,1] by integer polynomial coefficients. Standard library only.
No data, formula code or checking routine imported from the large proof.
"""
from math import comb
from itertools import combinations
from functools import cache

N=4
SIZE=2**N
DEG=9*N
def mul(f,g):
    h=[0]*(len(f)+len(g)-1)
    for i,a in enumerate(f):
        for j,b in enumerate(g):
            h[i+j]+=a*b
    return h
def linear_power(a,d):
    return [comb(d,i)*a**i for i in range(d+1)]

# a=z/(1+z). A transition with Hamming distance d has probability
# (1+2z)**(N-d) / (2**N * (1+z)**N).
@cache
def ninth(hist):
    f=[sum(hist[d]*comb(N-d,i)*(2**i) for d in range(N+1-i)) for i in range(N+1)]
    if f[0]!=SIZE//2:
        raise ValueError("nonbalanced input")
    u=mul(f,f)
    v=mul(u,u)
    return mul(mul(v,v),f)

def main():
    # Multiply gap by 320000 * 2**(10*N) * (1+z)**(9*N).
    signs=linear_power(2,9)
    signs[0]+=1
    base=[2**(10*N-10)*v for v in mul(signs,linear_power(1,DEG-9))]
    # delta is the minimum number of disagreements divided by SIZE.
    penalty=[0,0]+mul([1,2],linear_power(1,DEG-4))+[0]
    coords=[sum(1<<x for x in range(SIZE) if (x>>i)&1==b)
            for i in range(N) for b in (0,1)]
    passed=zeros=0
    dist=[[ (x^y).bit_count() for y in range(SIZE)] for x in range(SIZE)]
    for support in combinations(range(SIZE),SIZE//2):
        mask=sum(1<<y for y in support)
        k=min((mask^d).bit_count() for d in coords)
        coeff=base.copy()
        for x in range(SIZE):
            h=[0]*(N+1)
            for y in support:
                h[dist[x][y]]+=1
            row=ninth(tuple(h))
            for i,v in enumerate(row):
                coeff[i]-=v
        gap=[320000*v-2**(9*N)*k*b for v,b in zip(coeff,penalty,strict=True)]
        if min(gap)<0 or gap[0]!=0 or gap[-1]!=0 or (not any(gap))!=(k==0):
            raise ArithmeticError((support,gap))
        passed+=1
        zeros+=int(not any(gap))
    if passed!=comb(SIZE,SIZE//2) or zeros!=2*N:
        raise ArithmeticError((passed,zeros))
    print("PASS",passed,"balanced four-bit indicators; all 0 <= a <= 1; order 9; denominator 320000")
    print("Identically zero gaps:",zeros,"(exactly the signed coordinates)")
if __name__=="__main__":
    main()
