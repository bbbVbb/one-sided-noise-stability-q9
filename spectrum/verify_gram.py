"""Rerun the spatial audit with exact Gram positivity in place of Sturm.

This second pass reuses the same spatial formulas, assembly and subdivision,
but replaces Bernstein products, monomial controls and quartic checks.
It modifies only the current Python process.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb,lcm


def positive(x,y,Q):
    # Decide x + y sqrt(Q) > 0.
    if not Q or not y:
        return x>0
    if y>0:
        return x>=0 or y*y*Q>x*x
    return x>0 and x*x>y*y*Q

def gram(A,B,C,D,E):
    if A<=0 or E<=0:
        return False
    ae=A*E
    core=4*C*ae-A*D*D-E*B*B
    if core>0:
        return True
    Q=C*C+12*ae-3*B*D
    if Q<=0:
        return False
    # h=(C-sqrt(Q))/6. Test ae-h^2>0 and positive determinant.
    return (positive(36*ae-C*C-Q,2*C,Q)
            and positive(C**3-3*C*Q+27*core,2*Q,Q))

def bern(n,*linear):
    if len(linear)>n:
        raise ValueError("degree overflow")
    row=[F(1)]
    for l,h in linear:
        row=[l*x+(h-l)*y for x,y in zip(row+[0],[0]+row)]
    return [sum(F(comb(i,j),comb(n,j))*x for j,x in enumerate(row[:i+1])) for i in range(n+1)]

@lru_cache(4000)
def powers(l,h,q,n,m):
    D=lcm(*(comb(n,j) for j in range(m+1)))*q**m
    row=[]
    for i in range(n+1):
        row.append(tuple(sum((D//(q**j*comb(n,t)))*comb(j,t)*l**(j-t)*(h-l)**t*comb(i,t)
                             for t in range(min(i,j)+1)) for j in range(m+1)))
    return D,row

if __name__=="__main__":
    from verify_outer import prepare,need,MARGIN,TOP
    from center import Spatial
    from spectrum.primary import upper
    Spatial.bern=bern
    Spatial.powers=powers
    Spatial.quartic=gram
    rows=[]
    jobs=prepare()
    for name,t,digest in jobs:
        threshold=upper(t)+MARGIN
        leaves,depth,count=Spatial.audit(t,threshold,splits=6)
        need(leaves>=count>0,name)
        rows.append((leaves,depth,count))
        print("GRAM",name,threshold,leaves,depth,count,digest,flush=True)
    print("TOTAL",len(rows),"leaves",sum(r[0] for r in rows),"depth",max(r[1] for r in rows),
          "parts",sum(r[2] for r in rows))
