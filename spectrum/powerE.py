"""Exact order-nine spectrum bound for the joint powerE search.

Only integers and fractions affect the decision. No solver or search imports.
See PowerE.md, PowerD.md, PowerC.md and red/ConeReview.md. The standard table includes dim, lo, hi, ml, mh, wl, wh,
cuts, left, right. Input scale 10^4 for the box, 10^9 for the two raw vectors,
10^3 for cuts. No margin entry in either vector.
"""
from fractions import Fraction as Q
from math import comb,factorial,lcm,isqrt
from functools import lru_cache
import json,sys

BASE=10000
MUL=10**9
UNIT=10**16
Z=3*10**30
VT=tuple(Q(x,4) for x in (-1,1,-3,3,-8,8,-24,24))
TICKS=(200,400,600,850,1000,1250,1500,2000)
def need(x,*args):
    if not x:raise ValueError(*args)
def up(x,y):return -((-x)//y)
def expupper(x):
    y=sum(x**i/factorial(i) for i in range(51))
    if x>0:y+=x**51/factorial(51)/(1-x/52)
    return Q(-((-y*10**24)//1),10**24)
def scaled(x):
    v=x*Z
    need(v.denominator==1,'constant scale',x)
    return int(v)
def roundup(x,q=10**24):
    return Q(up(x.numerator*q,x.denominator),q)
def sqrtupper(x):
    need(x>=0)
    q=10**18
    return Q(1+isqrt(x.numerator*q*q//x.denominator),q)
def decay(x):
    """Upper bound exp(-x) for nonnegative rational x."""
    need(x>=0)
    # Truncate exp(x) from below, then invert.
    y=Q(1)
    for i in range(56,0,-1):y=1+x*y/i
    return roundup(1/y)
def atanterms(m,n):
    return sum(Q((-1)**j,(2*j+1)*m**(2*j+1)) for j in range(n))
PILO=Q("3.14159265358979")
need(PILO < 16*atanterms(5,12)-4*atanterms(239,5),'Machin')
CABS=Q('.797885')
need(CABS*CABS*PILO>2,'normal mean')
@lru_cache(maxsize=256)
def firstlevel(wl,W,m):
    """Diagonal coefficients for d=1, d>1, from low/m10/FirstLevel.md."""
    mid=(wl+W)/2
    S=sqrtupper(1/mid)
    if wl==0:return tuple(roundup(S*(i+mid)/2) for i in (1,0))
    correction=[Q(0),Q(0)]
    if m:
        R=sqrtupper(1/wl)
        x=m*R
        T=Q(1,4)+x*x/8+Q('.798')*x*decay(1/(2*x*x))
        T+=Q('.798')*Q('.858')*(2/PILO**2*decay(PILO**2/(16*x*x))
                                +Q('1.773')*x*(Q('.08')+Q('.18')*x*x))
        H=sqrtupper(1/W)
        # Apply the affine secant to w in [wl,W] before distributing
        # over I. Its extrapolations at I=0,1 need not bound sqrt(1/I).
        correction=[T*m*m*(R if W==wl else (R*(W-i)+H*(i-wl))/(W-wl))
                    for i in (1,0)]
    return tuple(roundup(CABS*(S*(i+mid)/2+y)) for i,y in zip((1,0),correction))

def split35(side,wl,W,m):
    """Virtual columns: covered positive and signed negative parts of p35."""
    h=side[35]
    cap=0
    if h>0 and wl>0:
        # floor(CABS*p23*(1+m^2/(2W))/(8 W^(3/2))) in the input scale.
        ratio=(CABS*side[23]*(1+m*m/(2*W))/8)**2/W**3
        cap=isqrt(ratio.numerator//ratio.denominator)
    return list(side)+[min(max(0,h),cap),min(0,h)]

def validate(t):
    for f in ('dim','lo','hi','ml','mh','wl','wh'):need(type(t[f]) is int,f)
    need(0<t['lo']<=t['hi']<BASE and 0<=t['wl']<=t['wh']<=BASE and t['wh']>0)
    need(0<=t['ml']<=t['mh']<=BASE and t['dim']>=3)
    need(all(type(c) is int and abs(c)<1000 for c in t['cuts']))
    need(tuple(t.get('ticks',TICKS))==TICKS and all(type(x) is int for x in t.get('ticks',TICKS)),'powerE uses eight fixed ticks')
    need(t['mh']<=3000,'row 74 requires mh <= .30')
    n=75+len(t['cuts'])
    for side in ('left','right'):
        p=t[side]
        need(len(p)==n+5*t['dim']+2 and all(type(x) is int for x in p),'row length or type')
        need(min(p[20:22])>0,'squares')
        need(not any(p[j] for j in (22,26,27,28,31,n)),'inactive')
        need(min(p[20:32]+p[36:46]+p[66:n])>=0,'main sign')
        for j in range(n+2,len(p),5):need(min(p[j+1:j+5])>=0,'aux sign',j)
    need(t['lo']<t['hi'] or t['left']==t['right'],'singleton')
    return n

def time(t,D):
    """Degree N control values of p_i a^j, as common-denominator integers."""
    l,h=t['lo'],t['hi']
    m=max(10,2*D+4)
    if l==h:
        den=MUL*BASE**m
        w=[l**i*BASE**(m-i) for i in range(m+1)]
        yield den,lambda j,k=0:t['left'][j]*w[k]
        return
    N=m+1
    B=lcm(*(comb(N,k) for k in range(N+1)))
    den=MUL*BASE**m*B
    columns=[[1]]
    for k in range(m):
        row=columns[-1]
        columns.append([l*x+h*y for x,y in zip(row+[0],[0]+row)])
    for k in range(N+1):
        z=B//comb(N,k)
        c=[]
        for j,row in enumerate(columns):
            r=m-j
            def v(i):
                return sum(row[p]*comb(r,i-p) for p in range(max(0,i-r),min(i,j)+1))*BASE**r*z
            c.append((v(k),v(k-1)))
        L,R=t['left'],t['right']
        def p(i,j=0,c=c):
            x,y=c[j]
            return L[i]*x+R[i]*y
        yield den,p

def finite(t,n,record=None):
    D=t['dim']
    W,wl,m,ml=(Q(t[k],BASE) for k in ('wh','wl','mh','ml'))
    mid=(W+wl)/2
    U=3*wl-2*m*m
    ext=max(m-Q(1,2),Q(0))*expupper(Q(-49,10)*(wl-m*m))
    F=mid**2*(6*mid-9*U)
    V=18*mid*(mid-U)
    C=max(0,18*W-9*U)*((W-wl)/2)**2
    first=firstlevel(wl,W,m)
    budget2=(W*(3*(W-wl)+4*m*m))**2
    W0=t['wh']
    def idx(d):return n+2+5*(d-1)
    base=[]
    for i,e,j,two in [(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,0),(0,1,0,1)]:
        z=[(0,1,0),(8,e,0),(13,1,0),(15,i,0),(16,i,0),(17,i,1),(24,-i,1),
           (25,W-i,0),(29,i-wl,0),(30,Q('.75')-i-Q('.43')*e+ext,0),
           (35,3*(wl+W)*i-3*wl*W-2*ml**4,0),(36,-i,1),(36,i,3),
           (37,-3*mid*(2*i-mid),4),(37,3*mid*(2*i-mid),6)]
        for k in (1,3,5,7):z.extend([(32,comb(8,k),k+1),(32,-comb(8,k),k+3)])
        for k,q in enumerate(TICKS,38):z.append((k,j+Q(q*q,10**6)*(F+V*(i-mid)+C),0))
        z.append((23,first[1-i],0))
        z.append((74,Q('.677')-i-Q('.2')*e,0))
        # Covered positive: 3 secant - 2 m^2 I. Negative: 3 tangent - 2 m^2 I.
        delta=2*ml**4-2*m*m*i
        z.extend([(-2,delta,0),(-1,delta-3*((W-wl)/2)**2,0)])
        for k,q in enumerate(VT,66):
            b=two/(2*abs(q))+abs(q)*budget2
            z.extend([(k,b,2),(k,-b,4)])
        for k,pow_ in [(54,0),(56,1),(58,2),(59,0),(60,0)]:z.append((k,2*mid*i-mid**2,pow_))
        base.append([(k,scaled(b),j0) for k,b,j0 in z if b])

    lim=[None,None]
    best=0
    tangent=0
    expanded=dict(t,left=split35(t['left'],wl,W,m),right=split35(t['right'],wl,W,m))
    for den,p in time(expanded,D):
        scale=den*Z
        need(scale%(UNIT*BASE)==0)
        unit=scale//UNIT
        def s(j,d=0):return p(j,d)-p(j,d+2)
        def edge(d):
            if d<2:return 0
            ev=d+d%2
            od=2*d+1-ev
            return p(46,ev)+p(47,od)+(ev-1)*s(48,ev)+(od-1)*s(49,od)+p(50,2*d+1)+(ev-1)*s(51,2*d+1)+(od-1)*s(52,2*d+1)

        cst=[sum(b*p(k,j) for k,b,j in row) for row in base]
        for e in (0,1):
            v=up(cst[1 if e else 3],unit)
            lim[e]=v if lim[e] is None else max(lim[e],v)
        tangent=max(tangent,Q(p(54)+p(56,1)+p(58,2)+p(59)+p(60),den))
        for d in range(1,D+1):
            j=idx(d)
            k=d-1
            e=1-d%2
            a=cst[0 if d==1 else 4 if d==2 else 1 if e else 2 if d==3 else 3]
            a+=Z*(p(5-e,2*d)+p(7-e,d)+k*(s(10-e,2*d)+s(12-e,d))
                  -p(13,2*d)-d*s(13,2*d-2)+k*k*(s(21-e,2*d)-s(21-e,2*d+2)))
            if d<D:a+=Z*p(j+1)
            if d>1:a+=Z*p(j+2)
            if 2<=d<D:a+=scaled(W)*p(j+3)-scaled(wl-2*min(d*m*m,W))*p(j+4)
            # Physical G,P,R. Below B,C,V are full cross coefficients.
            b=0 if d==1 else (1-e)*p(n+1)-p(idx(d-1))+edge(d-1)*Q(1,2)
            c=(1-e)*p(n+1)+(p(j) if d<D else 0)+edge(d)*(Q(1,2) if d<D else 1)
            u=p(53+e)+p(55+e,d-1)+p(57+e,2*d-2)
            v=2*p(53+e)+p(55+e,d-1)+p(55+e,d+1)+2*p(57+e,2*d)
            w=p(53+e)+p(55+e,d+1)+p(57+e,2*d+2)
            # M=P+R, H=a^(d-1)P+a^(d+1)R,
            # J=(1-a^2)((d-2)a^(d-1)P+d a^(d+1)R).
            u+=(d-2)*(s(62+e,d-1)+s(64+e,2*d-2))
            v+=(d-2)*s(62+e,d-1)+d*s(62+e,d+1)+2*(d-1)*s(64+e,2*d)
            w+=d*(s(62+e,d+1)+s(64+e,2*d+2))
            if d==2:
                b+=p(61)
                u+=p(59)+p(60)
                v+=p(60)
            def comm(jj):
                h=idx(jj)
                return p(h+4)-p(h+3) if 2<=jj<D else 0
            u+=comm(d-1)
            w-=comm(d+1)
            du=d*W0
            dw=(d+1)*W0
            # Congruence P=(dW)P', R=((d+1)W)R', no irrational entries.
            aa=a
            bb=int(b*(Z//BASE)*du)
            cc=int(c*(Z//BASE)*dw)
            uu=(u*du-p(idx(d-1)+1)*BASE)*du*(Z//BASE**2) if d>1 else 0
            ww=(w*dw-p((idx(d+1)+2) if d<D else (j+1))*BASE)*dw*(Z//BASE**2)
            vv=v*du*dw*(Z//BASE**2) if d>1 else 0
            if record is not None:record(d,scale,(aa,bb,cc,uu,vv,ww))
            def good(y):
                # Twice the matrix of the target minus the Gram form.
                r=2*(y*unit-aa)
                x=2*(y*(unit//BASE)*du-uu)
                z=2*(y*(unit//BASE)*dw-ww)
                if min(r,x,z)<0:return False
                if r*x<bb*bb or r*z<cc*cc or x*z<vv*vv:return False
                return r*(x*z-vv*vv)>=x*cc*cc+z*bb*bb+2*bb*cc*vv
            if not good(best):
                low=best
                high=max(10**8,2*low)
                while not good(high):high*=8
                while high-low>10**6:
                    mid0=(low+high)//2
                    if good(mid0):high=mid0
                    else:low=mid0
                best=high
    return Q(best,UNIT)*(3-wl),tangent*((W-wl)/2)**2,lim


def boxprod(a,b):
    x=(a[0]*b[0],a[1]*b[0],a[0]*b[1],a[1]*b[1])
    return min(x),max(x)
def prod(a,b):
    l,h=boxprod(a,b)
    return l//UNIT,up(h,UNIT)
def sums(*v):return sum(x for x,y in v),sum(y for x,y in v)
def times(k,v):return (k*v[0],k*v[1]) if k>=0 else (k*v[1],k*v[0])
def neg(v):return -v[1],-v[0]
def mag(v):return max(-v[0],v[1])

def tribound(diag,sq):
    need(len(diag)==len(sq)+1)
    def good(t):
        v=t-diag[0]
        for a,x in zip(diag[1:],sq):
            if v<=0:return False
            v=t-a-up(x,v)
        return v>=0
    if good(0):return 0
    l=0
    h=max(10**7,max(diag)+10**7)
    while not good(h):h*=8
    while h-l>10**6:
        m=(h+l)//2
        if good(m):h=m
        else:l=m
    return h

def tail(t,n,lim):
    D=t['dim']
    W=t['wh']
    wh,wl=Q(W,BASE),Q(t['wl'],BASE)
    lo,hi=t['lo'],t['hi']
    need(UNIT%MUL==UNIT%BASE==0)
    p=[times(UNIT//MUL,(min(x,y),max(x,y))) for x,y in zip(t['left'],t['right'])]
    largest=max(mag(x) for x in p)
    k=D+1
    while (k+2)**2*hi>BASE*(k+1)**2 or 40*largest*(k+2)**2*hi**k*10**10>UNIT*BASE**k:
        k+=10
        need(k<20000,'tail cutoff')
    K=k
    a=times(UNIT//BASE,(lo,hi))
    s=sums((UNIT,UNIT),neg(prod(a,a)))
    pp=[(UNIT,UNIT)]
    for i in range(2*K+2):pp.append(prod(a,pp[-1]))
    data=[]
    last=n+2+(D-1)*5+1
    for d in range(D+1,K+3):
        e=1-d%2
        B=p[n+1] if not e else (0,0)
        A=lim[e]+(p[last][1] if d==D+1 else 0)
        if d>K:
            data.append((d,A,B,p[53+e][1],(0,0),(0,0),0))
            continue
        # dth diagonal deviation from the exact parity limit.
        y=pp[d]
        j=times(d-1,prod(s,y))
        X=sums(prod(p[5-e],pp[2*d]),prod(p[7-e],y),
               prod(p[10-e],prod(y,j)),prod(p[12-e],j),
               neg(prod(p[13],sums(pp[2*d],times(d,prod(s,pp[2*d-2]))))),
               prod(p[21-e],prod(j,j)))
        A+=X[1]
        # H_d=a^(d-1)*(M_d-s R_d). First omitted edge n=D+1.
        u=prod(p[55+e],pp[d-1])
        v=prod(p[57+e],pp[2*d-2])
        # J=s a^(d-1)((d-2)M+(2-ds)R). Keep the sign of MR.
        x=prod(p[62+e],pp[d-1])
        z=prod(p[64+e],pp[2*d-2])
        f=sums((2*UNIT,2*UNIT),times(-d,s))
        C=sums(p[53+e],u,v,times(d-2,prod(s,sums(x,z))))[1]
        MR=prod(s,sums(neg(u),times(-2,v),prod(f,x),prod(sums(f,times(2-d,s)),z)))
        RR=prod(prod(s,s),sums(v,neg(prod(f,z))))[1]
        even=d+d%2
        odd=2*d+1-even
        alpha=sums(prod(pp[even],sums(p[46],times(even-1,prod(s,p[48])))),
                   prod(pp[odd],sums(p[47],times(odd-1,prod(s,p[49])))),
                   prod(pp[2*d+1],sums(p[50],prod(s,sums(times(even-1,p[51]),times(odd-1,p[52]))))))
        data.append((d,A,B,C,alpha,MR,RR))
    floor=max(0,1+max(x[3] for x in data))
    wstar=max(wl,min(wh,Q(1,2)))
    def cost(eta):
        diagonal=[]
        squares=[]
        prev=0
        for d,A,B,C,alpha,MR,RR in data:
            v=eta-C
            need(v>0)
            diagonal.append(A+prev+up(mag(B)**2,4*v))
            if d==K+2:break
            lower,higher=boxprod(B,MR)
            co=sums(alpha,(lower//(2*v),up(higher,2*v)))
            R=max(0,RR+up(mag(MR)**2,4*v))
            # R cost is transferred to next G diagonal. Cross term
            # contributes an off-diagonal magnitude of |co|sqrt((d+1)W)/2.
            prev=up((d+1)*W*R,BASE)
            squares.append(up(mag(co)**2*(d+1)*W,4*BASE))
        val=tribound(diagonal,squares)
        return (Q(val,UNIT)*(1-wl)+Q(eta,UNIT)*wstar*(1-wstar),eta,val)
    res=min(cost(floor+j) for j in (0,10**9,10**11,10**12,10**13,3*10**13,10**14,3*10**14,10**15,3*10**15,10**16))
    return res[0]+Q(1,10**10),K,Q(res[1],UNIT),Q(res[2],UNIT)

def compute(t):
    """Return upper, finite fee, tangent fee, tail fee, cutoff, M shift, G shift."""
    n=validate(t)
    finite_fee,tangent,lim=finite(t,n)
    tail_fee,K,eta,rho=tail(t,n,lim)
    total=finite_fee+tangent+tail_fee
    return Q(up(total.numerator*10**12,total.denominator),10**12),finite_fee,tangent,tail_fee,K,eta,rho

def upper(t):return compute(t)[0]
if __name__=='__main__':
    with open(sys.argv[1],encoding='utf-8-sig') as f:print(compute(json.load(f)))



