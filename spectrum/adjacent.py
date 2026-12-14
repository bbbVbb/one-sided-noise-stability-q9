"""Exact tridiagonal spectral upper bound for the seven adjacent-level rows.

Orders are k=0,1,... for degrees k+1. Edges n>=2 join n to n+1.
upper(t) returns a Fraction. Input scales are those of primary.py. An
optional ticks field lists the parameters in rows 38 onward, scale 10^3.
"""
from fractions import Fraction as Q
from math import lcm,comb,isqrt
if __package__:
    from .primary import (Poly,exp_upper,BASE,MUL,SCALE,require,powers,
                          controls,mixed,norm,ceildiv)
else:
    from primary import (Poly,exp_upper,BASE,MUL,SCALE,require,powers,
                         controls,mixed,norm,ceildiv)

UNIT=10**18
GUARD=10**9
RES=10**10
DEFAULT=[200,400,600,850,1000,1250,1500,2000]

def check_table(t):
    for key in ("lo","hi","ml","mh","wl","wh"):
        require(type(t[key]) is int,key)
    require(0<t["lo"]<=t["hi"]<BASE,"correlation")
    require(0<=t["ml"]<=t["mh"]<=BASE and 0<=t["wl"]<=t["wh"]<=BASE,"mass")
    cuts=t["cuts"]
    require(type(cuts) is list and all(type(c) is int and abs(c)<1000 for c in cuts),"cuts")
    n=len(t["left"])-len(cuts)-45
    ticks=t.get("ticks",DEFAULT if n==8 else DEFAULT[:2] if n==2 else None)
    require(type(ticks) is list and len(ticks)==n and all(type(v) is int and v>=0 for v in ticks),
            "unknown tick list")
    for end in ("left","right"):
        p=t[end]
        require(len(p)==45+n+len(cuts) and all(type(v) is int for v in p),"multipliers")
        require(p[20]>0 and p[21]>0,"quadratic weights")
        require(all(v>=0 for j,v in enumerate(p)
                    if j>=20 and j not in (32,33,34) and not 38+n<=j<45+n),"row signs")
        require(all(p[j]==0 for j in (22,23,26,27,28,31)),"inactive rows")
    require(t["lo"]!=t["hi"] or t["left"]==t["right"],"singleton interpolation")
    return tuple(Q(x,1000) for x in ticks)

def parts(t):
    ticks=check_table(t)
    js=38+len(ticks)
    lo,hi,ml,mh,wl,W=(Q(t[i],BASE) for i in ('lo','hi','ml','mh','wl','wh'))
    a=Poly(lo,hi-lo)
    r=a*a
    s=1-r
    p=[Poly(x,y-x) for x,y in zip(t['left'],t['right'])]
    mid=(wl+W)/2
    U=3*wl-2*mh*mh
    extra=max(0,mh-Q(1,2))*exp_upper(Q(-49,10)*(wl-mh*mh)) if mh>Q(1,2) else 0

    def constant(I,E,two):
        # Terms left after removing T, T**2 and a**(2k) parts.
        c=p[0]+E*p[8]+p[13]+I*(p[15]+p[16]+a*(p[17]-p[24])-a*s*p[36])
        c+=p[25]*(W-I)+p[29]*(I-wl)
        c+=p[30]*(Q(3,4)-I-Q(43,100)*E+extra)
        c+=p[32]*a*s*((1+a)**8-(1-a)**8)*Q(1,2)
        c+=p[35]*(3*(wl+W)*I-3*wl*W-2*ml**4)
        c-=3*p[37]*s*r*r*mid*(2*I-mid)
        u=mid**2*(6*mid-9*U)+18*mid*(mid-U)*(I-mid)+max(0,18*W-9*U)*((W-wl)/2)**2
        for i,z in enumerate(ticks,38):
            c+=p[i]*(two+u*z*z)
        return c
    # C0, C1, C2 and C_even: k=0, odd, 2 and even>=4.
    cs=[constant(1,0,0),constant(0,1,0),constant(0,0,1),constant(0,0,0)]
    varying=[]
    for E in (0,1):
        varying.append((p[7-E],s*p[12-E],
                        r*(p[5-E]-p[13])-s*p[13],
                        s*(r*p[10-E]-p[13]),r*s*s*p[21-E]))
    b,c,d,g,u,v,q=p[js:js+7]
    adjacent=[]
    # Edge n joins degrees n and n+1. Factor a^n and a^(2n).
    for E in (0,1):
        te,to=a**E,a**(1-E)
        adjacent.append((te*(b-s*(1-E)*d)+to*(c-s*E*g),
                         s*(te*d+to*g),a*(u-s*((1-E)*v+E*q)),a*s*(v+q)))
    polys=cs+list(varying[0])+list(varying[1])+list(adjacent[0])+list(adjacent[1])
    d=lcm(*(x.denominator for p0 in polys for x in p0))
    def integers(f):
        return tuple(x.numerator*(d//x.denominator) for x in f)
    return (d*MUL,list(map(integers,cs)),[tuple(map(integers,v)) for v in varying],
            [tuple(map(integers,v)) for v in adjacent])


def cutoff(hi,rows,edge,tol):
    diag=[tuple(map(norm,row)) for row in rows]
    off=[tuple(map(norm,row)) for row in edge]
    hp=SCALE
    for k in range(100001):
        t=ceildiv(hp*hi,BASE)
        if k>=4 and (k+1)**2*hi<=k*k*BASE:
            u=ceildiv(hp*hp,SCALE)
            rd=max((a+k*b)*t+(c+k*d+k*k*e)*u for a,b,c,d,e in diag)
            re=(k+1)*max((a+k*b)*hp+(c+k*d)*u for a,b,c,d in off)
            if rd+re<=tol:
                return k,rd,re
        hp=t
    raise ArithmeticError("adjacent tail did not close")

def assemble(t,order=8):
    """Return integer polynomials approximating the finite tridiagonal form."""
    scale,cs,diag,off=parts(t)
    den=scale*SCALE
    tol=den//GUARD
    K,tail,offtail=cutoff(t["hi"],diag,off,tol)
    const=[tuple(x*SCALE for x in p) for p in cs]
    while True:
        pw=powers(t["lo"],t["hi"],order,2*K)
        rows=[]
        edges=[(0,)]
        gd,ge=tail,offtail
        def add(c,A,x,B,y):
            z=[0]*max(len(c),len(A)+len(x)-1,len(B)+len(y)-1)
            z[:len(c)]=c
            for U,V in ((A,x),(B,y)):
                for i,u in enumerate(U):
                    if u:
                        for j,v in enumerate(V):
                            z[i+j]+=u*v
            return tuple(z)
        for k in range(K):
            C=const[k if k<=2 else 1 if k%2 else 3]
            A,B=mixed(diag[k%2],k)
            x,dx=pw[k+1]
            y,dy=pw[2*k]
            gd=max(gd,norm(A)*dx+norm(B)*dy)
            rows.append(add(C,A,x,B,y))
            # Edge n=k couples zero-based slots k-1 and k. Edge 1 is zero.
            if k>=2:
                a,b,c,d=off[k%2]
                U,V=mixed((a,b,c,d,(0,)*max(len(c),len(d))),k)
                x,dx=pw[k]
                ge=max(ge,(k+1)*(norm(U)*dx+norm(V)*dy))
                edges.append(add((),U,x,V,y))
            if gd+ge>2*tol and order<2*K:
                break
        if gd+ge<=2*tol or order>=2*K:
            require(len(rows)==K and len(edges)==K-1,"matrix length")
            return rows,edges,[const[1],const[3]],den,gd+ge,order
        order=min(2*K,2*order)

def psd(diag,squares,target):
    # Off-diagonal squares have units UNIT^2. Conservative Schur pivot.
    p=target-diag[0]
    for d,sq in zip(diag[1:],squares):
        if p<=0:
            return False
        p=target-d-ceildiv(sq,p)
    return p>=0

def matrix_upper(diag,squares,init):
    if init>=max(diag) and psd(diag,squares,init):
        return init
    hi=max(diag)+2*(1+isqrt(max(squares)))+1
    lo=max(init,max(diag)-1)
    require(psd(diag,squares,hi),"row-sum bracket")
    while hi-lo>RES:
        mid=(hi+lo)//2
        if psd(diag,squares,mid):
            hi=mid
        else:
            lo=mid
    return hi

def compute(t,order=8):
    require(type(order) is int and order>0,"truncation order")
    rows,edges,parity,den,guard,degree=assemble(t,order)
    n=max(map(len,rows+edges+parity))-1
    m,mat=controls(n)
    z=m*den
    def dot(p,c):
        return sum(q*v for q,v in zip(p,c))
    factor=t["wh"]*UNIT**2
    div=4*BASE*z*z
    best=None
    indices=[0] if t["hi"]==t["lo"] else [0,n]+list(range(1,n))
    for i in indices:
        c=mat[i]
        d=[ceildiv(dot(p,c)*UNIT,z) for p in rows]
        tail=max(ceildiv(dot(p,c)*UNIT,z) for p in parity)
        init=tail if best is None else max(best,tail)
        e=[ceildiv((j+2)*factor*dot(p,c)**2,div) for j,p in enumerate(edges)]
        best=matrix_upper(d,e,init)
    return Q(best,UNIT)+Q(guard,den),len(rows),n,Q(guard,den),degree

def upper(t):
    v=compute(t)[0]
    return Q(-((-v*10**12)//1),10**12)
