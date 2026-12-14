"""Ninth moment near a signed coordinate. Exact standard-library verifier."""
from math import comb, factorial, lcm
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import json

def check(x, context="failed"):
    if not x:
        raise ArithmeticError(context)

def halves(row):
    # de Casteljau at 1/2, both returned rows multiplied by 2**degree
    n = len(row)-1
    l, r = [], []
    for j in range(n,-1,-1):
        l.append(row[0] << j)
        r.append(row[-1] << j)
        row = [a+b for a,b in zip(row,row[1:])]
    return l,r[::-1]

def positive_1d(row, depth=0):
    if min(row)>=0: return 1
    check(depth<35 and min(row[0],row[-1])>=0,"cosine support")
    return sum(positive_1d(child,depth+1) for child in halves(row))

def level():
    # For E cos(14L/5) at small-set weights
    check(Q(11,100)*(1-Q(22,100)) < (Q(412,1000)-Q(11,100))**2)
    check(Q(16,100) / Q(412,1000) < Q(5,8)**2)
    check(sum((-1)**j*Q(157,100)**(2*j)/factorial(2*j) for j in range(6))>0)
    check(4*Q(157,100)**2 > Q(14,5)**2)
    check(sum(Q(98,25)**j/factorial(j) for j in range(16))>50)
    check(Q(18,100)**2 * 50 < 1 + (Q(14,5)**2-2*Q(7,4)**2)/2)
    count=0
    for label in (0,1):
        # t=x/5, cos(14t) lower Taylor bound of degree 34
        co=[0]*35
        for j in range(18):
            co[2*j]=876*(-1)**j*14**(2*j)*factorial(34)//factorial(2*j)
        co[0]+=(-740+label*10870)*factorial(34)
        co[1]-=50000*label*factorial(34)
        co[2]+=2373*25*factorial(34)
        den=lcm(*(comb(34,j) for j in range(35)))
        vals=[sum(co[j]*comb(i,j)*(den//comb(34,j)) for j in range(i+1)) for i in range(35)]
        count+=positive_1d(vals)
        check(2373*25-876-740+label*(10870-50000)>0 and 2*2373*5>10000)
    for d in (Q(11,100),Q(16,100)):
        check((Q(2373-740,10000)+Q(876,10000*50)+2*d*Q(1087,1000))**2 < 4*Q(412,1000)*d)
    print("Level one verified, cosine pieces",count,flush=True)

def center():
    check(Q(17321,10000)**2>3 and Q(17321,10000)+27*Q(22,100)**4<Q(18,10))
    check(27*Q(22,100)**2<=Q(18,10))
    count=0
    stack=[(Q(0),Q(19,100),Q(0),Q(20,100))]
    while stack:
        a,b,c,d=stack.pop()
        r,s=a*a,b*b
        m,M=1-2*d,1-2*c
        target=(1-d)*(36+126*r*(1+m*m)+84*r*r*(1+m*m+m**4)+9*r**3*(1+m*m+m**4+m**6))/64
        w=(1+s*M)/2
        v=s*d*w
        def cost(x):
            return 36*x**7*w+49*x**5*w*v*Q(54,10)**2*s/(1-s)+(56*x**5+35*x**4+20*x**3+10*x*x+4*x+1)*w*v*Q(324,100)
        if cost((1-a*m)/2)+cost((1+b*M)/2)+Q(1,2000)<=target:
            count+=1
            continue
        check(b-a+d-c>Q(1,10**8),"center unresolved")
        if b-a>=d-c:
            mid=(a+b)/2
            stack.extend(((a,mid,c,d),(mid,b,c,d)))
        else:
            mid=(c+d)/2
            stack.extend(((a,b,c,mid),(a,b,mid,d)))
    print("Centered expansion verified, rectangles",count,flush=True)

N=10**6        # correlation scale
W=10**8        # parameters on the unnormalized scale 256
E=10**14       # exponential bounds

def atanh2(z):
    check(0<=z<=Q(1,3))
    return 2*sum(z**(2*j+1)/(2*j+1) for j in range(18))
@lru_cache(None)
def neglog(d):
    z=Q(d,100)
    v=Q(0)
    while z<Q(1,2):
        z*=2
        v+=atanh2(Q(1,3))
    v+=atanh2((1-z)/(1+z))
    check(v>Q(18,10))
    return int(v*E)
@lru_cache(None)
def xp(d,a):
    l=neglog(d)
    z=l*8*(N*N-a*a)//(N*N+8*a*a)
    part=tot=E
    for j in range(1,90):
        part=part*z//(E*j)
        tot+=part
    return (E*E+tot-1)//tot

# Parameter-polynomial controls of degree 9 at a in [a0,a1]/N.
# Every result includes the positive factor binom(9,i).
def prod(*args):
    v=[1]
    for u,w in args+((1,1),)*(9-len(args)):
        v=[u*b+w*a for a,b in zip([0]+v,v+[0])]
    return v

def params(a0,a1,v0,v1):
    a=(a0,a1); p=(N-a0,N-a1); q=(N+a0,N+a1)
    C=[]
    for j in range(10):
        z=prod(*((p,)*j+(q,)*(9-j))); y=prod(*((q,)*j+(p,)*(9-j)))
        C.append([(u+v)*comb(9,j)*(W//2) for u,v in zip(z,y)])
    F=list(zip(*C))
    # columns alpha, labels, linear, U, U', w, V, V', R, R'
    vec=list(zip(v0,v1))
    lin=[prod(v) for v in vec]
    aU=[prod(v,a) for v in vec]
    a2U=[prod(v,a,a) for v in vec]
    a3U=[prod(v,a,a,a) for v in vec]
    a4U=[prod(v,a,a,a,a) for v in vec]
    margin=prod(p)
    for i in range(10):
        z=[v[i]*N**9 for v in lin]
        B=[v[i]*N**8 for v in aU]; C=[v[i]*N**7 for v in a2U]
        D=[v[i]*N**6 for v in a3U]; G=[v[i]*N**5 for v in a4U]
        # alpha, k, l, K, H, K^2, H^2, K^9, penalties kK,lH
        pts=z[:5]+[z[5]+z[8]+z[10],z[6]+z[9]+z[11],z[7],C[5]+B[8],C[6]+B[9]]
        # Expected value / delta <= alpha/delta + lin0 + lin1*delta + w*xp(delta,a)
        L0=sum(z[1:5])+margin[i]*(W//100)*N**8
        L1=0
        for j in (5,6):
            L0+=0 # weighted below to avoid division by 1000
            L1+=z[j]-C[j]
        for j in (8,9):
            L1+=z[j]-B[j]
        for j in (10,11):
            L0+=G[j]
            L1+=z[j]-G[j]
        C0=1000*L0+412*(sum(C[j]-D[j] for j in (5,6))+sum(C[j]-G[j] for j in (10,11)))
        yield i,F[i],pts,(z[0],C0,L1)

def price(d,a0,a1,v0,v1):
    m=prod((v0[7],v1[7]),(xp(d,a0),xp(d,a1)))
    return [v*N**9 for v in m]

# Space tensor controls. 252 is divisible by all degree-9 binomial coefficients.
sp=[[(252//comb(9,j))*comb(i,j) for j in range(10)] for i in range(10)]
def point(F,pts):
    alpha,k,h,x,y,xx,yy,w,xk,yh=pts
    # each control scaled by 252**2
    rows=[]
    for i in range(10):
        line=[]
        for j in range(10):
            cost=alpha+F[0]
            cost*=252**2
            cost+=252*(x*sp[i][1]+y*sp[j][1]+xx*sp[i][2]+yy*sp[j][2]+w*sp[i][9])
            cost-=sum(F[t]*sp[i][t]*sp[9-j][9-t] for t in range(j,i+1))
            line.append(cost)
        rows.append(line)
    for b,c in ((0,0),(1,0),(0,1),(1,1)):
        yield [[val+252*(b*(252*k-xk*sp[i][1])+c*(252*h-yh*sp[j][1])) for j,val in enumerate(line)] for i,line in enumerate(rows)]

def cover(rows,depth=0):
    if all(min(row)>=0 for row in rows):return 1
    if depth>=44 or min(rows[0][0],rows[0][9],rows[9][0],rows[9][9])<0:return 0
    left,right=zip(*(halves(row) for row in rows))
    n=cover(list(zip(*left)),depth+1)
    if not n:return 0
    m=cover(list(zip(*right)),depth+1)
    return n+m if m else 0

def verify(lo,hi,a0,a1,v0,v1,verbose=False):
    check(0<=lo<hi<=16 and 0<=a0<a1<=N)
    for v in (v0,v1):
        check(len(v)==12 and all(type(x) is int for x in v))
        check(min(v[0],*v[5:])>=0)
        if lo==0:check(v[0]==0)
    ds=[lo,hi] if lo else [hi]
    vals=[price(d,a0,a1,v0,v1) for d in ds]
    allpars=list(params(a0,a1,v0,v1))
    for i,F,pts,(alpha,C0,L1) in allpars:
        for d,row in zip(ds,vals):
            bound=E*(100000*alpha+d*C0+10*d*d*L1)+1000*d*row[i]
            if bound>0:
                if verbose:print("price fail",lo,hi,a0,a1,i,d)
                return 0
    n=0
    for i,F,pts,_ in allpars:
        for bc,rows in enumerate(point(F,pts)):
            m=cover(rows)
            if not m:
                if verbose:print("point fail",lo,hi,a0,a1,i,bc)
                return 0
            n+=m
    return n

def allchecks(data):
    prev=0; count=leaves=0
    for lo,hi,knots in data:
        check(type(lo) is int and type(hi) is int and lo==prev and len(knots)>=2)
        prev=hi
        check(knots[0][0]==19*N//100 and knots[-1][0]==N)
        for (a0,v0),(a1,v1) in zip(knots,knots[1:]):
            check(type(a0) is int and type(a1) is int)
            n=verify(lo,hi,a0,a1,v0,v1,True)
            check(n>0,"uncertified interval")
            count+=1;leaves+=n
        print("Distance",lo,hi,"percent, intervals",len(knots)-1,flush=True)
    check(prev==12)
    print("Certified parameter intervals",count,"spatial leaves",leaves,flush=True)

if __name__=="__main__":
    level()
    center()
    allchecks(json.loads(Path(__file__).with_name("near9_table.json").read_text()))
    print("All exact ninth moment near-coordinate checks passed.")
