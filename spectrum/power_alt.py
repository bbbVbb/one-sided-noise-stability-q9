"""Independent certificate check for the degree-9 polynomial spectral cap, standard library.

blocks, correction and local adapted from R3 independentspec/check.py.
New proof of the cap using convexity in level k at fixed z = a**k, affine
bounds on z and bivariate Bernstein controls. No import of power.py or primary.py.
"""
from fractions import Fraction as F
from math import comb, lcm

GRID = 10_000
COEF = 10**9
DEG = 11

def ceil(x, d):
    return -((-x) // d)

def check(t):
    coeffs=t['poly']
    if not isinstance(coeffs,list) or len(coeffs)!=10 or any(type(c) is not int for c in coeffs):
        raise TypeError("integer polynomial of degree <= 9 required")
    for n in ('lo', 'hi', 'ml', 'mh', 'wl', 'wh'):
        if type(t[n]) is not int:
            raise TypeError(n)
    if not (0 <= t['lo'] <= t['hi'] < GRID and
            0 <= t['ml'] <= t['mh'] <= GRID and
            0 <= t['wl'] <= t['wh'] <= GRID):
        raise ValueError("table endpoints")
    if type(t['cuts']) is not list or any(type(x) is not int for x in t['cuts']):
        raise TypeError("cut list")
    if any(abs(x) >= 1000 for x in t["cuts"]):
        raise ValueError("undefined normalized cut")
    for side in ('left','right'):
        p = t[side]
        if type(p) is not list or len(p) != 40 + len(t['cuts']) or any(type(x) is not int for x in p):
            raise TypeError(side)
        if any(p[j] < 0 for j in range(20, len(p)) if j not in (32,33,34)):
            raise ValueError("negative constrained multiplier")
        if not p[20] or not p[21] or any(p[j] for j in (22,23,26,27,28,31)):
            raise ValueError("forbidden multiplier")

def correction(m, w, grid):
    """Outward approximation of max(m-1/2,0) exp(4.9(m^2-w))."""
    if m <= F(1,2):
        return F(0), F(0)
    x = F(49,10) * (m*m-w)
    v = abs(x)
    term = total = F(1)
    j = 0
    while True:
        j += 1
        term = term * v / j
        if v < j+1:
            tail = term * (j+1) / (j+1-v)
            if tail * grid < 1:
                break
        total += term
    low, high = total, total + tail
    if x < 0:
        low, high = 1/high, 1/low
    low *= (m-F(1,2))*grid
    high *= (m-F(1,2))*grid
    return F(low // 1, grid), F(ceil(high.numerator, high.denominator),grid)

def blocks(t):
    """Integer polynomials in a. Columns 0..3 are A(even,odd,0,2),
       then B,C,D,E,F for even and again B,C,D,E,F for odd.
       Row 30 uses the lower approximation. 'error' covers its entire gap.
    """
    check(t)
    lo, hi = t['lo'], t['hi']
    left, right = t['left'], t['right']
    if lo == hi:
        if left != right:
            raise ValueError("single-point mismatch")
        hi += 1  # only to represent the constant interpolated multiplier
    ml, mh, wl, wh = [F(t[n],GRID) for n in ('ml','mh','wl','wh')]
    cap = max(left[30],right[30])
    extra, up = correction(mh,wl, 10**18 * (cap+1))
    error = (up-extra) * cap / COEF
    q = (wl+wh)/2
    u = 3*wl - 2*mh*mh
    remainder = max(0,18*wh-9*u)*((wh-wl)/2)**2
    ss = [[0]*(DEG+1) for _ in range(14)]

    def add(row, i, deg=0, c=1):
        row[deg] += (hi*left[i] - lo*right[i]) * c
        row[deg+1] += GRID*(right[i]-left[i]) * c

    for loc in range(4):
        a = ss[loc]
        I = int(loc == 2)
        odd = int(loc == 1)
        for i, c in ((0,1), (8,odd), (13,1), (15,I), (16,I), (25,wh-I), (29,I-wl),
                     (30,F(75-43*odd,100)-I+extra),
                     (35,3*(wl+wh)*I - 3*wl*wh - 2*ml**4)):
            add(a,i,0,c)
        add(a,17,1,I)
        add(a,24,1,-I)
        # From P'(a)-P'(-a), only even degrees of P contribute.
        for j in (2,4,6,8):
            factor=F(j*t["poly"][j],8*10**10)
            add(a,32,j,factor)
            add(a,32,j+2,-factor)
        add(a,36,1,-I)
        add(a,36,3,I)
        add(a,37,4,-3*q*(2*I-q))
        add(a,37,6,3*q*(2*I-q))
        h = q*q*(6*q-9*u)+18*q*(q-u)*(I-q)+remainder
        for i,b in ((38,1),(39,4)):
            add(a,i,0,int(loc == 3)+F(b,25)*h)
    for odd in (0,1):
        b,c,d,e,f = ss[4+5*odd:9+5*odd]
        add(b,7-odd,1)
        add(c,12-odd,1)
        add(c,12-odd,3,-1)
        add(d,5-odd,2)
        add(d,13,0,-1)
        add(e,10-odd,2)
        add(e,10-odd,4,-1)
        add(e,13,0,-1)
        add(e,13,2)
        add(f,21-odd,2)
        add(f,21-odd,4,-2)
        add(f,21-odd,6)
    div = lcm(*(x.denominator for p in ss for x in p))
    pc = tuple(tuple(x.numerator*(div//x.denominator) for x in p) for p in ss)
    return pc, div*(hi-lo)*COEF, error

def local(pc, mid, radius, den):
    """Polynomials in x, a=(mid+radius*x)/den. Extra denominator den**DEG."""
    mat = [[comb(i,j)*radius**j*mid**(i-j)*den**(DEG-i)
            for i in range(j, DEG+1)] for j in range(DEG+1)]
    return tuple(tuple(sum(a*b for a,b in zip(row[j:],v))
                       for j,v in enumerate(mat)) for row in pc)

from functools import lru_cache

UNIT=10**35
UNIT2=2*UNIT**2
W=tuple(comb(DEG+2,i) for i in range(DEG+3))
T=tuple(tuple(comb(DEG-j,i-j) for j in range(i+1)) for i in range(DEG+1))

def power(a,d,k):
    # left-to-right exponentiation with directed rounding, UNIT fixed point
    if k<0:
        raise ValueError("negative exponent")
    x=y=UNIT
    for c in bin(k)[2:]:
        x=x*x//UNIT
        y=ceil(y*y,UNIT)
        if c=='1':
            x=x*a//d
            y=ceil(y*a,d)
    return x,y

def cutoff(pc,den,hi,tol):
    # h^(k/2) <= ((1+h)/2)^k; k ((1+h)/2)^k <= 2/(1-h)
    n=4
    r=ceil(2*GRID,GRID-hi)
    norms=[max(sum(map(abs,pc[i])),sum(map(abs,pc[i+5]))) for i in range(4,9)]
    b,c,d,e,f=norms
    while n<=2**29:
        x=power(hi+GRID,2*GRID,n)[1]
        err=F(UNIT*x*(b+c*r)+x*x*(d+e*r+f*r*r),den*UNIT**2)
        if err<=tol:
            return n,err
        n*=2
    raise ArithmeticError("tail not certified")

def weighted(row):
    # Represent in x^i (1-x)^(n-i), i.e. binomial times ordinary controls.
    return tuple(sum(v*q for v,q in zip(a,row)) for a in T)

def accepts(t,cap,info=None,maxnodes=200000):
    if not isinstance(cap,(F,int)):
        raise TypeError("rational cap required")
    pc,den,extra=blocks(t)
    cap=F(cap)-extra
    K,err=cutoff(pc,den,t["hi"],F(1,10**10))
    @lru_cache(2048)
    def data(lo,hi,d):
        a=local(pc,lo,hi-lo,d)
        rows=tuple(weighted(r) for r in a)
        q=den*d**DEG
        return rows,(cap*q*UNIT2)//1,((cap-err)*q)//1
    get=lru_cache(5000)(power)
    def passes(i,u,v,lo,hi,d):
        rows,target,tail=data(lo,hi,d)
        a=rows[i]
        if u<0:
            return all(x<=tail*comb(DEG,j) for j,x in enumerate(a))
        b,c,e,f,g=rows[4+5*(u%2):9+5*(u%2)]
        # Chord of a**u above; central tangent of a**v below.
        H=get(lo,d,u)[1],get(hi,d,u)[1]
        if v==0:
            L=UNIT,UNIT
        else:
            m=get(lo+hi,2*d,v)[0]
            l,r=get(lo+hi,2*d,v-1)
            L=m-ceil((hi-lo)*v*r,2*d),m+(hi-lo)*v*l//(2*d)
            if L[0]<0:
                L=0,0
        for k in ((u,v) if u<v else (u,)):
            B=tuple(x+k*y for x,y in zip(b,c))
            C=tuple(x+k*(y+k*z) for x,y,z in zip(e,f,g))
            for (l,r),(h,s) in ((L,L),(H,H),(L,H)):
                p,q=(l+h)*UNIT,(r+s)*UNIT
                m,n,o=2*l*h,2*(l*s+r*h),2*r*s
                # Weighted controls in degree DEG+2 for each y-control.
                t0=t1=0
                for j,(x,y,z) in enumerate(zip(a,B,C)):
                    X=x*UNIT2
                    Y=y*p
                    Z=y*q
                    w=t0+X+Y+z*m
                    if w>target*W[j]:
                        return False
                    t0=t1+2*X+Y+Z+z*n
                    t1=X+Z+z*o
                if t0>target*W[-2] or t1>target:
                    return False
        return True
    groups=[(i,-1,-1) for i in (0,1)]+[(2,0,0),(1,1,1),(3,2,2)]
    for i,left in [(1,3),(0,4)]:
        if left<K:
            groups.append((i,left,K-2+i))
    stack=[(i,u,v,t['lo'],t['hi'],GRID) for i,u,v in groups]
    nodes=0
    while stack:
        i,u,v,lo,hi,d=stack.pop()
        nodes+=1
        if nodes>maxnodes:
            raise ArithmeticError("rectangle limit exceeded")
        if passes(i,u,v,lo,hi,d):
            continue
        if u<v and (lo==hi or (v-u)*(d-lo)*d >= ((hi-lo)*v)**2):
            pivot=u+2*((v-u)//4)
            stack.extend(((i,u,pivot,lo,hi,d),(i,pivot+2,v,lo,hi,d)))
        elif lo<hi and d<GRID<<50:
            stack.extend(((i,u,v,2*lo,lo+hi,2*d),(i,u,v,lo+hi,2*hi,2*d)))
        else:
            return False
    if info is not None:
        info.update(cutoff=K,nodes=nodes)
    return True
