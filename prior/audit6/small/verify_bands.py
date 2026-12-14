"""Exact joint W,D certificates. Python 3.10+ standard library only."""
from fractions import Fraction as Q
from pathlib import Path
from math import factorial,comb,lcm
import json
from check import expneg, product_bounds, check_positive, check_maj5

if not __debug__: raise RuntimeError("assertions required")
M5=Q(45,64)
edges=[
    (".42",".25","0.703125","0.703125"),
    (".40",".28","0.703125","0.703125"),
    (".35",".22",".6875","0.703125"),
    (".30",".20",".677",".6875"),
    (".20",".15",".659",".677")]
def assumption(m,H,l,target,d):
    if not d:return None
    # If w+H*D >= 45/64 and g is not MAJ5, any gap d' with
    # 0<d'<=.05 is impossible. D<=d' since MAJ5 is odd.
    assert target==M5 and Q(".05")<=d<=Q(".1")
    assert expneg((Q(".75")-H)/Q(".1"))<Q(1,80)
    if d>Q(".05"):
        # phi(z)=.75z-2z^2 log(4/z) is concave on [.05,.1].
        # Test phi at both endpoints .05 and d.
        for s in (Q(".05"),d):
            assert expneg((Q(".75")*s-(M5-l))/(2*s*s))<s/4
    return Q(15,8)-d

def poly(A,C,H,terms):
    assert A>1 and H>=0
    cost=sum(abs(c) for f,c in terms)
    X=next(Q(z) for z in range(4,16) if 2*(A-1)*z>A and C+(A-1)*z*z-max(A*z,H)>cost)
    n=2*(int(Q(3,2)*X*max(f for f,c in terms))+12)
    n+= (2-n)%4  # n=2 mod 4, lower cosine degree
    assert n%4==2
    coefden=lcm(A.denominator,C.denominator,H.denominator,
                  *[c.denominator for f,c in terms])
    freqden=lcm(*[f.denominator for f,c in terms])
    scale=factorial(n)*freqden**n*coefden
    p=[0]*(n+1)
    for f,c in terms:
        v=int(c*scale)
        num=int(X*f*freqden)**2
        for j in range(0,n+1 if c>0 else n,2):
            p[j]+=v
            if j<n:
                v,r=divmod(-v*num,freqden**2*(j+1)*(j+2))
                assert r==0
    p[0]+=int(C*scale)
    p[2]+=int((A-1)*X*X*scale)
    # Polarization in degree n with a common n! factor.
    h=[factorial(j)*factorial(n-j) for j in range(n+1)]
    b=[sum(comb(i,j)*p[j]*h[j] for j in range(0,i+1,2)) for i in range(n+1)]
    out=[]
    for o in (0,1):
        assert C+(A-1)*X*X-A*o*X-H*(1-o)>cost
        ctl=[z-int(H*(1-o)*scale)*h[0]-i*int(A*o*X*scale)*h[1] for i,z in enumerate(b)]
        out.append(check_positive(ctl))
    return out,n

def verify(row,m,H,T):
    lo,hi,d,C,A,terms=row
    l,h,d,C,A=map(Q,(lo,hi,d,C,A))
    assert l<h
    assert C.denominator<=10**10 and A.denominator<=10**10
    terms=[(Q(f),Q(c)) for f,c in terms]
    S5=assumption(m,H,l,T,d)
    cost=C
    den=10**10
    for f,c in terms:
        low,high=product_bounds(m,l,h,f,S5)
        low=Q(low*den//1,den)
        high=-Q((-high*den)//1,den)
        cost+=c*(high if c>0 else low)
    assert cost<max(T,l),("cost",m,H,lo,hi,cost,T)
    leaves,n=poly(A,C,H,terms)
    return cost-max(T,l)+T,sum(leaves),n

def run():
    check_maj5()
    certs=json.loads(Path(__file__).with_name("bands2.json").read_text())
    assert len(certs)==len(edges)
    for vals,rows in zip(edges,certs):
        m,H,T,upper=map(Q,vals)
        assert 0<m<=Q(".42") and 0<H<Q(".43") and T<=upper
        lo=Q(rows[0][0])
        # The elementary estimate w+.43D<=.75 covers the lower interval.
        assert lo+H*(Q(".75")-lo)/Q(".43")<T
        v=[]
        for row in rows:
            assert Q(row[0])==lo
            v.append(verify(row,m,H,T))
            lo=Q(row[1])
        assert lo==upper
        print("m",m,"D",H,"target",T,"window count",len(rows),
              "spatial leaves",sum(a[1] for a in v),"max degree",max(a[2] for a in v),
              "min row margin",T-max(a[0] for a in v),flush=True)
    print("PASS. All joint W,D bounds.")
if __name__=="__main__":run()
