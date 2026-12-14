"""Independent whole-window tridiagonal check. All quantities integer or Fraction.
Only call the official verifier to get a proposed upper threshold.
No dependency on its diagonal, edge, polynomial, tail, or eigenvalue code.
"""
from pathlib import Path
import sys,json
from math import comb,lcm,factorial
from fractions import Fraction as Q
from functools import cache
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from spectrum.adjacent import upper
N=48
H=10000
Z=10**30
S=10**54
D=10**16
M=10**9
C=lcm(*(comb(N-1,j) for j in range(N)))
MAT=[[comb(i,j)*C//comb(N-1,j) for j in range(i+1)] for i in range(N)]
DEN=S*C*N*Z*M

def need(test,*arg):
    if not test:raise ArithmeticError(*arg)
def ceil(x,y):
    return -((-x)//y)

def verify(t,bound,diagonal_only=False):
    lo,hi=t['lo'],t['hi']
    w0,w,m0,m=map(lambda k:Q(t[k],H),('wl','wh','ml','mh'))
    need(0<lo<=hi<H and 0<=w0<=w<=1 and 0<=m0<=m<=1)
    P=list(zip(t['left'],t['right']))
    ts=t.get('ticks',[200,400,600,850,1000,1250,1500,2000])
    m0j=38+len(ts)
    need(len(P)==m0j+7+len(t['cuts']))
    Pmax=max(abs(x) for side in P for x in side)
    k=50
    # The missing diagonal and off-diagonal form errors together are
    # at most 30 * pmax * (k+1)^2 * h^k. Require at most 10^-12.
    while ((k+1)**2*hi>k*k*H or
           30*Pmax*(k+1)**2*10**12*hi**k>M*H**k): k+=25
    K=k
    @cache
    def powctl(j):
        # Exact binomial expansion, direct floors, never multiply a truncated power.
        den=H**j
        v=[]
        x=lo**j
        for i in range(min(j+1,N)):
            v.append(x*S//den)
            if i<j:x=(x*(j-i)*(hi-lo))//((i+1)*lo)
        err=ceil(hi**j*S,den)-sum(v)
        need(err>=0)
        b=[sum(a*y for a,y in zip(vec,v)) for vec in MAT]
        return [(N-i)*z for i,z in enumerate(b)]+[0],[0]+[(i+1)*z for i,z in enumerate(b)],err

    def combine(terms):
        # Each tuple is row number, scalar multiplier, exponent of a.
        bypower={}
        for index,x,j in terms:
            if not x or P[index]==(0,0):continue
            y=x*Z
            need(y.denominator==1)
            p,r=P[index]
            u,v=bypower.get(j,(0,0))
            bypower[j]=(u+int(y)*p,v+int(y)*r)
        out=[0]*(N+1)
        err=0
        for j,(l,r) in bypower.items():
            a,b,e=powctl(j)
            err+=max(abs(l),abs(r))*e
            out=[v+l*x+r*y for v,x,y in zip(out,a,b)]
        return out,err

    q=(w0+w)/2
    U=3*w0-2*m*m
    x=Q(-49,10)*(w0-m*m)
    v=sum(x**j/factorial(j) for j in range(61))
    if x>0:v+=x**61/factorial(61)/(1-x/62)
    extra=Q(-((-max(m-Q(1,2),0)*v*Z)//1),Z)
    def baseline(I,E,J):
        t=[(0,1,0),(8,E,0),(13,1,0),(15,I,0),(16,I,0),(17,I,1),(24,-I,1),
           (25,w-I,0),(29,I-w0,0),(30,Q('.75')-I-Q('.43')*E+extra,0),
           (35,3*(w0+w)*I-3*w0*w-2*m0**4,0),(36,-I,1),(36,I,3),
           (37,-3*q*(2*I-q),4),(37,3*q*(2*I-q),6)]
        for j in range(1,9,2):
            t.extend([(32,comb(8,j),j+1),(32,-comb(8,j),j+3)])
        c=q*q*(6*q-9*U)+18*q*(q-U)*(I-q)+max(0,18*w-9*U)*((w-w0)/2)**2
        for i,z in enumerate(ts,38):t.append((i,J+Q(z*z,10**6)*c,0))
        return combine(t)
    fixed=[baseline(1,0,0),baseline(0,1,0),baseline(0,0,1),baseline(0,0,0)]
    g=max(e for _,e in fixed)
    h=0
    diagonal=[]
    sq=[[0]*(N+1)]
    for n in range(1,K+1):
        # True degree n. Use the original k=n-1 entries and expand J explicitly.
        k=n-1
        e=int(n%2==0)
        z=2*n
        vals,err=combine([(5-e,1,z),(7-e,1,n),(10-e,k,z),(10-e,-k,z+2),
                          (12-e,k,n),(12-e,-k,n+2),(13,n-1,z),(13,-n,z-2),
                          (21-e,k*k,z),(21-e,-2*k*k,z+2),(21-e,k*k,z+4)])
        base,delta=fixed[0 if n==1 else 1 if e else 2 if n==3 else 3]
        diagonal.append([ceil((x+y)*D,DEN) for x,y in zip(vals,base)])
        g=max(g,err+delta)
        if n==1 or n==K:continue
        # Edge n links degrees n and n+1. The first edge is zero.
        a=n+n%2
        b=n+1-n%2
        j=m0j
        vals,err=combine([(j,1,a),(j+1,1,b),(j+2,a-1,a),(j+2,1-a,a+2),
                          (j+3,b-1,b),(j+3,1-b,b+2),(j+4,1,a+b),
                          (j+5,a-1,a+b),(j+5,1-a,a+b+2),
                          (j+6,b-1,a+b),(j+6,1-b,a+b+2)])
        h=max(h,(n+1)*err)
        sq.append([ceil(x*x*D*D*t['wh']*(n+1),4*H*DEN**2) for x in vals])
    guard=Q(g+h,Z*S*M)+Q(1,10**12)
    target=((bound-guard)*D)//1
    if diagonal_only:
        # With all seven extra multipliers zero, every entry is scalar.
        # Subdivide its degree-48 controls, rounding midpoint averages upward.
        need(all(p==(0,0) for p in P[m0j:m0j+7]))
        def prove(row,depth=0):
            if max(row)<=target:return
            need(row[0]<=target and row[-1]<=target and depth<30,'scalar',lo,hi,target,row[0],row[-1])
            left=[]; right=[]
            while row:
                left.append(row[0]);right.append(row[-1])
                row=[(a+b+1)//2 for a,b in zip(row,row[1:])]
            prove(left,depth+1)
            prove(right[::-1],depth+1)
        for row in diagonal:prove(row)
        for i in (1,3):prove([ceil(d*D,DEN) for d in fixed[i][0]])
        return K,guard
    for i in (1,3):
        need(max(fixed[i][0])*D<=target*DEN,'infinite diagonal',lo,hi,i)
    # Leading principal determinants on all 49 control matrices.
    need(len(diagonal)==K and len(sq)==K-1)
    for j in range(N+1):
        a=1
        b=target-diagonal[0][j]
        need(b>0,'leading entry',lo,hi,j)
        for n in range(1,K):
            a,b=b,(target-diagonal[n][j])*b-sq[n-1][j]*a
            need(b>0,'minor',lo,hi,j,n)
    return K,guard

if __name__=='__main__':
    strip=int(sys.argv[1]) if len(sys.argv)>1 else 4400
    pts=[]
    for f in sorted((ROOT/'high'/'joint'/('tables%d'%strip)).glob('*.json')):
        t=json.loads(f.read_bytes())
        if pts:need(pts[-1]==t['lo'])
        else:pts.append(t['lo'])
        pts.append(t['hi'])
        v=upper(t)
        K,g=verify(t,v)
        print('PASS',f.name,'target',v,'K',K,'error',float(g),flush=True)
    print('PASS adjacent PSD',pts,len(pts)-1,'tables, degree',N)

