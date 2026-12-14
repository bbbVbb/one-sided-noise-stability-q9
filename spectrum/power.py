"""Exact spectrum upper bound for the stationary degree-9 polynomial certificates.

upper(t) returns a fractions.Fraction in actual units. No sampling or
floating-point comparisons. See Power.md and Spectrum.md.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb,lcm

BASE=10000
MUL=10**9
SCALE=10**32
TOL=10**7

def require(ok,msg):
    if not ok:
        raise ValueError(msg)

def check_table(t):
    require(type(t['poly']) is list and len(t['poly'])==10 and
            all(type(x) is int for x in t['poly']),"integer polynomial of length 10 required")
    for k in ('lo','hi','ml','mh','wl','wh'):
        require(type(t[k]) is int,'integer required for '+k)
    require(0<=t['lo']<=t['hi']<BASE,'invalid correlation interval')
    require(0<=t['ml']<=t['mh']<=BASE and 0<=t['wl']<=t['wh']<=BASE,
            'invalid mass bounds')
    require(all(type(c) is int and -1000<c<1000 for c in t['cuts']),'invalid cuts')
    for side in ('left','right'):
        p=t[side]
        require(len(p)==40+len(t['cuts']) and all(type(x) is int for x in p),
                'invalid multipliers')
        require(all(x>=0 for j,x in enumerate(p) if j>=20 and j not in (32,33,34)),
                'inequality sign')
        require(p[20]>0 and p[21]>0,'zero square multiplier')
        require(all(p[j]==0 for j in (22,23,26,27,28,31)),'unused row')
    require(t['lo']!=t['hi'] or t['left']==t['right'],'degenerate interpolation')

class Poly(tuple):
    """Short polynomials over the rationals in ascending coefficient order."""
    def __new__(cls,*xs):
        return tuple.__new__(cls,xs)

    def __add__(p,q):
        if isinstance(q,Poly):
            if len(p)<len(q):
                p,q=q,p
            return Poly(*(a+b for a,b in zip(p,q)),*p[len(q):])
        return Poly(p[0]+q,*p[1:])
    __radd__=__add__

    def __neg__(p):
        return Poly(*(-x for x in p))

    def __sub__(p,q):
        return p+(-q)

    def __rsub__(p,q):
        return (-p)+q

    def __mul__(p,q):
        if isinstance(q,Poly):
            z=[0]*(len(p)+len(q)-1)
            for j,x in enumerate(p):
                for k,y in enumerate(q):
                    z[j+k]+=x*y
            return Poly(*z)
        return Poly(*(x*q for x in p))
    __rmul__=__mul__

    def __pow__(p,n):
        y=Poly(1)
        for _ in range(n):
            y=y*p
        return y

def exp_upper(x):
    """Round a positive-series enclosure up to 24 decimal places."""
    require(-5<=x<=5,'exponent')
    u=v=Q(1)
    for j in range(1,51):
        u=u*x/j
        v+=u
    # For x<=0 the even Taylor polynomial is an upper bound.
    if x>0:
        v+=u*x/(51-x)
    d=10**24
    return Q(-((-v*d)//1),d)

def parts(t):
    lo,hi,ml,mh,wl,W=(Q(t[i],BASE) for i in ('lo','hi','ml','mh','wl','wh'))
    a=Poly(lo,hi-lo)
    r=a*a
    s=1-r
    p=[Poly(x,y-x) for x,y in zip(t['left'],t['right'])]
    mid=(wl+W)/2
    U=3*wl-2*mh*mh
    extra=max(0,mh-Q(1,2))*exp_upper(Q(-49,10)*(wl-mh*mh)) if mh>Q(1,2) else 0

    # t['poly'] lists the coefficients in ascending order, unit 10^-10.
    # Horner evaluation retains the two signed derivative arguments.
    plus=minus=Poly(Q(9*t['poly'][9],10**10))
    for j in range(8,0,-1):
        coef=Q(j*t["poly"][j],10**10)
        plus=plus*a+coef
        minus=minus*(-a)+coef
    stationary=a*s*(plus-minus)*Q(1,16)

    def constant(I,E,two):
        # Terms left after removing T, T**2 and a**(2k) parts.
        c=p[0]+E*p[8]+p[13]+I*(p[15]+p[16]+a*(p[17]-p[24])-a*s*p[36])
        c+=p[25]*(W-I)+p[29]*(I-wl)
        c+=p[30]*(Q(3,4)-I-Q(43,100)*E+extra)
        c+=p[32]*stationary
        c+=p[35]*(3*(wl+W)*I-3*wl*W-2*ml**4)
        c-=3*p[37]*s*r*r*mid*(2*I-mid)
        u=mid**2*(6*mid-9*U)+18*mid*(mid-U)*(I-mid)+max(0,18*W-9*U)*((W-wl)/2)**2
        c+=p[38]*(two+u/25)+p[39]*(two+4*u/25)
        return c
    # C0, C1, C2 and C_even: k=0, odd, 2 and even>=4.
    cs=[constant(1,0,0),constant(0,1,0),constant(0,0,1),constant(0,0,0)]
    varying=[]
    for E in (0,1):
        varying.append((p[7-E],s*p[12-E],
                        r*(p[5-E]-p[13])-s*p[13],
                        s*(r*p[10-E]-p[13]),r*s*s*p[21-E]))
    polys=cs+list(varying[0])+list(varying[1])
    d=lcm(*(x.denominator for p0 in polys for x in p0))
    def integers(f):
        return tuple(x.numerator*(d//x.denominator) for x in f)
    return d*MUL,list(map(integers,cs)),[tuple(map(integers,v)) for v in varying]

def norm(v):
    return sum(map(abs,v))

def cut_level(h,rows,eps):
    # Bounds for every k>=K, once k*h**k is decreasing.
    n=0
    hp=SCALE
    sizes=[list(map(norm,row)) for row in rows]
    while True:
        if n>=4 and (n+1)*h<=n*BASE:
            t=(hp*h+BASE-1)//BASE
            u=(hp*hp+SCALE-1)//SCALE
            rem=max((a+n*b)*t+(c+n*d+n*n*e)*u for a,b,c,d,e in sizes)
            if rem<=eps:
                return n,rem
        n+=1
        hp=(hp*h+BASE-1)//BASE
        require(n<=100000,'spectral tail too long')

def powers(l,h,L,n):
    # Each returned vector underestimates coefficients of SCALE*a**k.
    v=[SCALE]
    H=SCALE
    out=[(v,0)]
    for _ in range(n):
        j=len(v)
        w=[v[0]*l//BASE]+[(v[i]*l+v[i-1]*(h-l))//BASE for i in range(1,j)]
        if j<=L:
            w.append(v[-1]*(h-l)//BASE)
        v=w
        H=(H*h+BASE-1)//BASE
        out.append((v,H-sum(v)))
    return out

@lru_cache(None)
def controls(n):
    s=lcm(*(comb(n,j) for j in range(n+1)))
    return s,[[comb(i,j)*(s//comb(n,j)) for j in range(i+1)] for i in range(n+1)]

def poly_upper(p,eps):
    # Integer upper bound on max p over [0,1].
    while len(p)>1 and p[-1]==0:
        p.pop()
    endpoint=max(p[0],sum(p))
    err=sum((1-j)*x for j,x in enumerate(p) if j>=2 and x<0)
    if err<=4*eps:
        return endpoint+(err+3)//4
    den,mat=controls(len(p)-1)
    row=[sum(u*v for u,v in zip(r,p)) for r in mat]
    # Exact de Casteljau at one half with denominator clearing on each child.
    stack=[(row,den)]
    answer=endpoint
    while stack:
        x,z=stack.pop()
        hi=max(x)
        if hi<=max(x[0],x[-1])+z*eps:
            answer=max(answer,-((-hi)//z))
            continue
        n=len(x)-1
        left,right=[],[]
        for j in range(n,-1,-1):
            left.append(x[0]<<j)
            right.append(x[-1]<<j)
            x=[a+b for a,b in zip(x,x[1:])]
        stack.extend(((left,z<<n),(right[::-1],z<<n)))
    return answer

def mixed(v,k):
    a,b,c,d,e=v
    A=list(a)+[0]*(len(b)-len(a))
    B=list(c)+[0]*(len(e)-len(c))
    for i,w in enumerate(b):
        A[i]+=k*w
    for i,w in enumerate(d):
        B[i]+=k*w
    for i,w in enumerate(e):
        B[i]+=k*k*w
    return A,B

def sequential(t):
    """Return (bound, controlling k, first tail index, power truncation degree)."""
    check_table(t)
    scale,cs,rows=parts(t)
    D=scale*SCALE
    eps=D//TOL
    K,tail=cut_level(t['hi'],rows,eps)
    constants=[[x*SCALE for x in v] for v in cs]
    best,key=max((poly_upper(constants[i][:],eps)+tail,('tail',int(i==1))) for i in (1,3))
    L=16
    while True:
        pw=powers(t['lo'],t['hi'],L,2*K)
        ok=True
        for k in range(K):
            A,B=mixed(rows[k%2],k)
            x,ex=pw[k+1]
            y,ey=pw[2*k]
            corr=norm(A)*ex+norm(B)*ey
            if corr>eps and L<2*K:
                L=min(2*K,2*L)
                ok=False
                break
            c=constants[k if k<=2 else (1 if k%2 else 3)]
            p=c+[0]*(max(len(y)+len(B),len(x)+len(A))-1-len(c))
            for f,g in ((A,x),(B,y)):
                for j,r in enumerate(f):
                    if r:
                        for i,w in enumerate(g):
                            p[i+j]+=r*w
            if p[0]+sum(max(0,q) for q in p[1:])+corr<=best:
                continue
            value=poly_upper(p,eps)+corr
            if value>best:
                best,key=value,k
        if ok:
            return Q(best,D),key,K,L


def ceildiv(a,b):
    return -((-a)//b)

def power_box(x,d,n):
    # Integer enclosure of SCALE*(x/d)**n by repeated squaring.
    l,h=x*SCALE//d,ceildiv(x*SCALE,d)
    u=v=SCALE
    while n:
        if n&1:
            u=u*l//SCALE
            v=ceildiv(v*h,SCALE)
        n//=2
        l=l*l//SCALE
        h=ceildiv(h*h,SCALE)
    return u,v

def fast_tail(h,rows,eps):
    sizes=[list(map(norm,row)) for row in rows]
    k=4
    while k<=2**28:
        if (k+1)*h<=k*BASE:
            t=power_box(h,BASE,k+1)[1]
            u=power_box(h,BASE,2*k)[1]
            rem=max((a+k*b)*t+(c+k*d+k*k*e)*u for a,b,c,d,e in sizes)
            if rem<=eps:
                return k,rem
        k*=2
    raise ArithmeticError("tail rounding precision exhausted")

def split_poly(row):
    n=len(row)-1
    left,right=[],[]
    for j in range(n,-1,-1):
        left.append(row[0]<<j)
        right.append(row[-1]<<j)
        row=[a+b for a,b in zip(row,row[1:])]
    return left,right[::-1]

def derivs(p):
    n=len(p)-1
    q=[x-y for x,y in zip(p,p[1:])]
    return (max(map(abs,p)),n*max(map(abs,q)),
            n*(n-1)*max(abs(x-y) for x,y in zip(q,q[1:])))

class Segment:
    # All controls have a common denominator, times 2**shift.
    def __init__(self,lo,hi,base,shift,p):
        self.lo=lo
        self.hi=hi
        self.base=base
        self.shift=shift
        self.p=p
        self.d=list(map(derivs,p))
        self.children=None

    def halves(self):
        if self.children is None:
            L,R=zip(*(split_poly(v) for v in self.p))
            l,h,d,k=self.lo,self.hi,self.base,self.shift+len(L[0])-1
            self.children=(Segment(2*l,l+h,2*d,k,L),Segment(l+h,2*h,2*d,k,R))
        return self.children

def blocked(t):
    """High-correlation algorithm using integer degree slabs and linear interpolation."""
    check_table(t)
    lo,hi=t['lo'],t['hi']
    require(lo>0,'positive lower correlation needed by blocked method')
    scale,cs,rows=parts(t)
    eps0=scale*SCALE//(4*TOL)
    K,tail=fast_tail(hi,rows,eps0)
    # Build all coefficient polynomials for C + a^k A + a^(2k) B,
    # absorbing one extra a into A. Elevate all to a common degree.
    ps=[tuple(BASE*x for x in c) for c in cs]
    for row in rows:
        ps.extend(Poly(*f)*Poly(lo,hi-lo) if j<2 else
                  tuple(BASE*x for x in f) for j,f in enumerate(row))
    n=max(map(len,ps))-1
    m,mat=controls(n)
    den=scale*SCALE*BASE*m
    eps=den//(2*TOL)
    raw=[tuple(sum(x*y for x,y in zip(v,f)) for v in mat) for f in ps]
    root=Segment(lo,hi,BASE,0,raw)
    best,key=max(((poly_upper([x*SCALE for x in cs[i]],eps0)+tail)*BASE*m,
                  ('tail',int(i==1))) for i in (1,3))
    @lru_cache(4096)
    def powers_at(x,d,k):
        return power_box(x,d,k)
    stack=[]
    # Level index, inclusive endpoints in a fixed parity and the rectangle.
    for k in range(3): stack.append((k,k,k,root))
    for j,k in [(1,3),(3,4)]:
        while k<K:
            end=min(K-1,2*k)
            end-=(end-k)%2
            stack.append((j,k,end,root))
            k=end+2
    cells=0
    while stack:
        j,u,v,seg=stack.pop()
        cells+=1
        l,h,d=seg.lo,seg.hi,seg.base
        i=4+5*(u%2)
        a,b,c,g,e=seg.p[i:i+5]
        co=seg.p[j]
        # One-sided estimates at the four corners.
        corner=None
        for k in ((u,v) if u<v else (u,)):
            for where,x in ((0,l),(-1,h)):
                if where==-1 and l==h: continue
                A=a[where]+k*b[where]
                B=c[where]+k*g[where]+k*k*e[where]
                tl,th=powers_at(x,d,k)
                ul=tl*tl//SCALE
                uh=ceildiv(th*th,SCALE)
                val=co[where]*SCALE+A*(th if A>=0 else tl)+B*(uh if B>=0 else ul)
                if corner is None or val>corner:
                    corner=val
                    leader=k
        z=1<<seg.shift
        anchor=ceildiv(corner,z)
        if anchor>best:
            best,key=anchor,leader
        # Error for linear interpolation along each of the two axes.
        tm=powers_at(h,d,u)[1]
        um=ceildiv(tm*tm,SCALE)
        h1=h-l
        h2=d-l
        rx=seg.d[j][2]*SCALE*l*l
        rk=0
        for j0,s,mult in [(i,tm,1),(i+2,um,2)]:
            a0,a1,a2=seg.d[j0]
            b0,b1,b2=seg.d[j0+1]
            c0,c1,c2=seg.d[j0+2] if mult==2 else (0,0,0)
            p=a0+v*(b0+v*c0)
            p1=a1+v*(b1+v*c1)
            p2=a2+v*(b2+v*c2)
            w=mult*v*h1
            rx+=s*(p2*l*l+2*w*l*p1+w*w*p)
            w=mult*h2
            rk+=s*(v-u)**2*(2*c0*l*l+2*w*l*(b0+2*v*c0)+w*w*p)
        if corner*8*l*l+rx+rk <= (best+eps)*z*8*l*l:
            continue
        if u<v and (rk>=rx or l==h):
            mid=u+2*((v-u)//4)
            stack.extend(((j,u,mid,seg),(j,mid+2,v,seg)))
        else:
            require(l<h and seg.shift<128*n,'interpolation precision exhausted')
            left,right=seg.halves()
            stack.extend(((j,u,v,left),(j,u,v,right)))
    return Q(best+eps,den),key,K,cells

def compute(t):
    # Avoid storing large power vectors at a near 1 or on a wide interval.
    if t['lo']>0 and (t['hi']>=9800 or t['hi']-t['lo']>=500):
        return blocked(t)
    return sequential(t)

def upper(t):
    """Upper bound in actual units. No extra spatial margin is included."""
    v=compute(t)[0]
    return Q(-((-v*10**12)//1),10**12)
