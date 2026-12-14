"""Entire-spectrum positive-definiteness for nearjoint/Protocol40.

spec(x,y,w,v,d0,l,h,cap) returns a nonnegative integer. Add it to
both mass entries 10 and 41 at both endpoints, in the raw input units,
before the spatial checks. No floating-point arithmetic or external solver.
"""
from fractions import Fraction as Q
from math import comb,lcm
from functools import lru_cache

AT=10000
S=10**25
EPS=S//100000

def need(ok,msg):
    if not ok:
        raise ValueError(msg)

@lru_cache(100)
def powers(x,y,K,z):
    # Lower polynomial coefficients in the local x-coordinate.
    L=lcm(*(comb(z,i) for i in range(z+1)))
    matrix=[tuple(comb(i,j)*L//comb(z,j) for j in range(i+1)) for i in range(z+1)]
    a=[S]+[0]*z
    out=[]
    upper=S
    worst=0
    for n in range(2*K+2):
        out.append(tuple(sum(q*r for q,r in zip(a,row))//L for row in matrix))
        # Lost mass in the monomial expansion plus one unit for control rounding.
        worst=max(worst,(n+2)**2*(1+upper-sum(a)))
        a=[(x*q+(y-x)*r)//AT for q,r in zip(a,[0]+a)]
        upper=(upper*y+AT-1)//AT
    return out,worst

@lru_cache(200)
def cutoff(y,M):
    # Bound every diagonal omission and either adjacent edge incident on it.
    K=4
    while K<100000:
        if y*(K+1)**2<=AT*K*K:
            def ok(j):
                return (100*M*(j+1)**2*y**j*10**6<=AT**j and
                        M*82**j*10**6<=100**j)
            if ok(K):
                a=max(4,K//2)
                while a+1<K:
                    b=(a+K)//2
                    if y*(b+1)**2<=AT*b*b and ok(b):
                        K=b
                    else:
                        a=b
                return K
        K*=2
    raise ArithmeticError("tail cap reached")

# H_j = a^j A + a^(j+1) B + a^(2j+1) C.
def mixed(w,v,i,n):
    g=[(n-i)*u+i*t for u,t in zip(w,v)]
    m=g[100:115]
    return g,m[:4],m[4:8],(2*m[8],m[9],m[9],2*m[10]),m[11:15]

def diagonal(g,j,anti,X,Y):
    q=j-1
    def part(i):
        c=g[i+10]+(j%2)*g[i+13]+(j==1)*g[i+11]
        return (c*S + g[i+14]*anti - (g[i+3]+q*g[i+6])*X
                - (g[i+4]+q*g[i+7]+q*q*g[i+12]+j*g[i+8])*Y)
    a,b=part(0),part(31)
    c=g[65]*S+2*(g[64]+q*g[69])*X+(g[63]+2*q*g[68])*Y
    if j==1:
        W=g[78]-g[86]
        u=g[72]*S+g[74]*X
        v=g[73]*S+g[75]*X
        a-=W*S+u
        b+=v-W*S
        c+=v-u-2*W*S
    if j==3:
        W=sum(g[88:100])*S
        a-=W
        b-=W
        c-=2*W
    # Actual signed off-diagonal is -c/2.
    return 4*a,4*b,-2*c

def H(g,j,X,Y,Z):
    # X=a^j,Y=a^(j+1),Z=a^(2j+1). All scaled by S.
    _,A,B,C,D=g
    q=j-1
    return tuple((A[t]+q*B[t])*X+(A[r]+j*B[r])*Y+(C[r]+j*D[r]+q*D[t])*Z
                 for r,t in enumerate((0,2,1,3)))

def first_g(g,X,h):
    # Twice the coefficient vector of the first-block density correction.
    _,A,B,C,D=g
    v=h[0]+h[1]-h[2]-h[3]
    # G0 = columns of sum eps_u t_v M + rows of sum eps_v t_u M
    u=[]
    for i in (0,1):
        row=(sum(A[2*i:2*i+2])-sum(B[2*i:2*i+2]))*S
        row+=(sum(C[2*i:2*i+2])-sum(D[2*i:2*i+2])+A[i]+A[2+i])*X
        u.append(2*row)
    return u[0]-v,u[1]+v

def build(x,y,w,v,d0,l,h,cap):
    # Both mass terms are exact constants. Exclude them so adding a
    # certified charge cannot change the cutoff, controls, or guard.
    M=max(1,max(abs(c) for vec in (w,v) for i,c in enumerate(vec) if i not in (10,41)))
    K=cutoff(y,M)
    for z in (6,9,13,18,25,35,50):
        pc,rem=powers(x,y,K,z)
        if 100*M*rem<EPS:
            break
    n=z+1
    # Strict guard covers approximation, omitted tail and signed rounding.
    step=4*n*S
    guard=4*n*(100*M*rem+EPS)
    # In the product with an affine multiplier the lower endpoint contributes
    # (n-i)/n and the upper endpoint i/n.
    left=[mixed(w,tuple([0]*115),i,n) for i in range(n+1)]
    right=[mixed(tuple([0]*115),v,i,n) for i in range(n+1)]
    powers82=[]
    a,b=-1,1
    for j in range(K+1):
        powers82.append(a*S//b)
        a*=-82
        b*=100
    batches=[]
    for i in range(n+1):
        j0=min(i,z)
        j1=max(0,i-1)
        g,r=left[i],right[i]
        diags=[]
        edges=[]
        for j in range(1,K+1):
            P,Q2=pc[j],pc[2*j]
            D=diagonal(g[0],j,powers82[j],P[j0],Q2[j0])
            E=diagonal(r[0],j,powers82[j],P[j1],Q2[j1])
            a,b,c=(u+t for u,t in zip(D,E))
            a-=guard
            b-=guard
            if j<K:
                Y,Z=pc[j+1],pc[2*j+1]
                L=H(g,j,P[j0],Y[j0],Z[j0])
                R=H(r,j,P[j1],Y[j1],Z[j1])
                if j==1:
                    x0,x1=first_g(g,P[j0],L)
                    y0,y1=first_g(r,P[j1],R)
                    F,G=x0+y0,x1+y1
                    fixed=[]
                    for t in {l-d0,h-d0}:
                        u=t.numerator
                        q=t.denominator
                        fixed.append((a+(-2*u*F)//q-2,b+(2*u*G)//q-2,c+(u*(F-G))//q))
                    A,B,C,D=(u+t for u,t in zip(L,R))
                    edges.append((A+C,B+D,A+C,B+D))
                else:
                    edges.append(tuple(2*(u+t) for u,t in zip(L,R)))
            if j>1:
                diags.append((a,b,c))
        batches.append((fixed,list(zip(range(K,1,-1),diags[::-1],edges[::-1]))))
    for g in (w,v):
        for odd in (0,1):
            a=(g[10]+odd*g[13])*step-guard
            b=(g[41]+odd*g[44])*step-guard
            c=-g[65]*(step//2)
            batches.append(([(a,b,c)],[]))
    return batches,step

def good(batch,k,num,den):
    fixed,rows=batch
    r=t=u=0
    for j,(a,b,c),(A,B,C,D) in rows:
        a+=k-r
        b+=k-t
        c-=u
        det=a*b-c*c
        if a<=0 or det<=0:
            return False
        f=j*num
        z=det*den
        x,y=A*b-B*c,B*a-A*c
        h,l=C*b-D*c,D*a-C*c
        # Round the Schur correction upward in Loewner order.
        r=f*(x*A+y*B)//z+2
        t=f*(h*C+l*D)//z+2
        u=f*(x*C+y*D)//z
    for a,b,c in fixed:
        a+=k-r
        b+=k-t
        if a<=0 or a*b<=(c-u)**2:
            return False
    return True

@lru_cache(128)
def spec(x,y,w,v,d0,l,h,cap):
    need(type(x) is int and type(y) is int and 0<x<=y<AT,"endpoints")
    need(len(w)==len(v)==115 and all(type(u) is int for u in w+v),"row vector")
    need(all(type(t) in (Q,int) for t in (d0,l,h,cap)) and
         0<=l<=h<=1 and 0<=d0<=1 and 0<=cap<=1,"mass envelope")
    batches,step=build(x,y,w,v,d0,l,h,cap)
    best=0
    num,den=cap.numerator,cap.denominator
    order=sorted(range(len(batches)-4),key=lambda j:abs(2*j+5-len(batches)))
    for index in [-4,-3,-2,-1]+order:
        batch=batches[index]
        if good(batch,best*step,num,den):
            continue
        lo=best
        hi=max(10000,best*2)
        while not good(batch,hi*step,num,den):
            hi*=2
        while lo+1<hi:
            mid=(hi+lo)//2
            if good(batch,mid*step,num,den):
                hi=mid
            else:
                lo=mid
        best=hi
    need(all(good(batch,best*step,num,den) for batch in batches),"final check")
    return best
