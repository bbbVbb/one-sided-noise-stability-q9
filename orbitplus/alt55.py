"""Independent Protocol40 check: midpoint expansion, forward matrix elimination."""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb
import json,sys
from pathlib import Path

S=10**32
A=10000
ORDER=((0,1),(0,2),(1,1),(1,2))
ROWS=tuple((u,v,r,c) for u,v in ORDER for r in range(2) for c in range(2) if u!=v or r<=c)

@lru_cache(128)
def stop(y,M):
    # k^2 b^k <= (16/(1-b))^2 b^(7*k/8), b=max(.82,y/10000)
    b=max(8200,y)
    j=5
    while 100*M*(16*A)**2*b**(7*j)*10000>(A-b)**2*A**(7*j):
        j+=5
        if j>3000:
            raise ValueError("tail out of range")
    return 8*j

@lru_cache(16)
def signs(z):
    # Controls of (2u-1)^j in degree z before normalizing by C(z,i).
    return tuple(tuple(sum(comb(j,r)*comb(z-j,i-r)*(-1)**(j-r)
                            for r in range(max(0,i-z+j),min(i,j)+1))
                       for j in range(z+1)) for i in range(z+1))

@lru_cache(24)
def centered(x,y,K,z):
    mid=x+y
    radius=y-x
    d=2*A
    W=signs(z)
    seq=[]
    loss=0
    # Exact binomial terms times S, all rounded down separately by direct division.
    for n in range(2*K+2):
        p=min(z,n)
        co=[comb(n,r)*mid**(p-r)*radius**r for r in range(p+1)]
        b=mid**(n-p)*S
        den=d**n
        vec=[u*b//den for u in co]
        # Negative local coordinates are covered by absolute coefficient sums.
        tail=((2*y)**n*S+den-1)//den-sum(vec)
        loss=max(loss,(n+2)**2*(tail+1))
        seq.append(tuple(sum(v*h for v,h in zip(vec,row))//comb(z,i) for i,row in enumerate(W)))
    return seq,loss

def forms(t,n,F,P,U,V,T,anti):
    # Ordinary matrix entries times 4; adjacent coefficients times 2.
    def diag(i):
        d=t[i+10]+(t[i+11] if n==1 else 0)+(t[i+13] if n%2 else 0)
        return (d*F-t[i+14]*anti*F//S-t[i+3]*P-t[i+4]*U
                -(n-1)*(t[i+6]*P+t[i+7]*U)-n*t[i+8]*U-(n-1)**2*t[i+12]*U)
    a,b=diag(0),diag(31)
    c=-(t[63]*U+2*t[64]*P+t[65]*F+2*(n-1)*(t[68]*U+t[69]*P))
    if n==1:
        d=t[72]*F+t[74]*P
        e=t[73]*F+t[75]*P
        p=(t[78]-t[86])*F
        a-=d+p
        b+=e-p
        c+=d-e+2*p
    if n==3:
        d=sum(t[88:100])*F
        a-=d
        b-=d
        c+=2*d
    m=[0]*4
    g=[0,0]
    W=(F,P,0)
    eps=(1,1,-1)
    for val,(u,v,r,h) in zip(t[100:],ROWS):
        if val:
            l=V if u==0 else T
            q=P if u==0 else T
            m[2*r+h]+=val*l*(n if v==2 else 1)
            m[2*h+r]+=val*q*(n-1 if v==2 else 1)
            if n==1:
                g[h]+=val*eps[u]*W[v]
                g[r]+=val*eps[v]*W[u]
    if n==1:
        diff=m[0]+m[1]-m[2]-m[3]
        g=[2*g[0]-diff,2*g[1]+diff]
        m=[m[0]+m[2],m[1]+m[3]]*2
    else:
        m=[2*x for x in m]
    return 4*a,4*b,2*c,*m,*g

def positive(A,B,C):
    return A>0 and A*B>C*C

def forward(F,cap):
    # Eliminate in increasing degree, checking the residual correction
    # via the exact principal minors at every step.
    r=t=u=0
    for j,(a,b,c,x,y,z,w) in enumerate(F,1):
        a-=r
        b-=t
        c-=u
        if not positive(a,b,c):
            return False
        num=(j+1)*cap.numerator
        den=(a*b-c*c)*cap.denominator
        p=num*(b*x*x-2*c*x*z+a*z*z)
        q=num*(b*y*y-2*c*y*w+a*w*w)
        m=num*(b*x*y-c*(x*w+y*z)+a*z*w)
        u=(2*m+den)//(2*den)
        r=p//den+2
        t=q//den+2
        if not positive(r*den-p,t*den-q,u*den-m):
            return False
    return True

def accepts(x,y,w,v,d0,l,h,cap):
    if not (type(x) is int and type(y) is int and 0<x<=y<A and len(w)==len(v)==115
            and all(type(u) is int for u in tuple(w)+tuple(v))
            and all(type(u) in (int,Q) for u in (d0,l,h,cap))
            and 0<=cap<=1 and 0<=l<=h<=1 and 0<=d0<=1):
        raise ValueError("incorrect inputs")
    M=max(1,max(map(abs,tuple(w)+tuple(v))))
    K=stop(y,M)
    for z in (55,70,85):
        P,loss=centered(x,y,K,z)
        if 100*M*loss*10000<S:
            break
    else:
        raise ValueError("correlation window too wide")
    unit=4*(z+1)*S
    reserve=unit//1000
    for t in (w,v):
        for b in (0,1):
            if not positive(unit*(t[10]+b*t[13])-reserve,
                            unit*(t[41]+b*t[44])-reserve,-(unit//2)*t[65]):
                return False
    anti=[(-82)**j*S//100**j for j in range(K+1)]
    for i in range(z+2):
        rows=[]
        def part(t,k,j,n):
            return forms(t,n,k*S,k*P[n][j],k*P[2*n][j],k*P[n+1][j],k*P[2*n+1][j],anti[n])
        for n in range(1,K+1):
            left=part(w,z+1-i,min(z,i),n)
            right=part(v,i,max(0,i-1),n)
            a,b,c,r,s,t,u,g,hg=(q+e for q,e in zip(left,right))
            if n==1:
                G,H=g,hg
            rows.append((a-reserve,b-reserve,c,r,s,t,u))
        a,b,c,*edge=rows[0]
        for dd in {l-d0,h-d0}:
            rows[0]=(a+(-2*dd*G)//1-2,b+(2*dd*H)//1-2,c+(dd*(G-H))//1,*edge)
            if not forward(rows,cap):
                return False
    return True

def check(row):
    l,h,x,y,d,L,U,mode,w,v=row
    cap=Q(U,1000)-(1-2*Q(h,1000))**2
    return accepts(x,y,w,v,Q(d,1000),Q(l,1000),Q(h,1000),cap)

if __name__=="__main__":
    files=list(map(Path,sys.argv[1:])) or sorted(Path(__file__).resolve().parent.glob("band*.json"))
    if not files:
        raise ValueError("no files")
    for f in files:
        t=json.loads(f.read_text(encoding="utf-8-sig"))
        rows=[t] if type(t[0]) is int else t
        for row in rows:
            if not check(row):
                raise ArithmeticError((f.name,row[:8]))
        print("PASS",f.name,len(rows),flush=True)


