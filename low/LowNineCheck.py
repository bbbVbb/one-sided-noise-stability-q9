from collections import Counter,defaultdict
from math import comb,factorial as fac,isqrt
from fractions import Fraction as F
def factcounts(s):
    t=1
    for n in Counter(s).values():t*=fac(n)
    return t
def partitions(K,S):
    # x[u] counts pairings after inserting these slots with u left open.
    def generate(a,d,x,p):
        if d>=8 and x.get(0,0):
            b=a.count(1); c=a.count(2)
            odds=tuple(j for j in a if j>2 and j%2)
            even=tuple(j for j in a if j>2 and j%2==0)
            e,f=len(odds),len(even)
            if not (d==8 and (b,c,e,f)==(5,0,1,0)):
                N=fac(e)*fac(f)//(factcounts(odds)*factcounts(even))
                multin=fac(9)//(fac(9-len(a))*factcounts(a))
                yield d//2,(b,c,e,f),N,multin*x[0]*(isqrt(S*S//p)+1)
        if len(a)==9:return
        for j in range(a[-1] if a else 1,min(2*K-d,K)+1):
            y=defaultdict(int)
            for u,t in x.items():
                z=0 if len(a)==8 else 2*K-d-j
                for m in range(max(0,(u+j-z+1)//2),min(j,u)+1):
                    y[u+j-2*m]+=t*comb(u,m)*comb(j,m)*fac(m)
            if y:yield from generate(a+(j,),d+j,y,p*fac(j))
    yield from generate((),0,{0:1},1)
def cauch(K,S,r):
    p=defaultdict(int)
    for k,t,N,v in partitions(K,S):
        p[t]+=F(v*v,N)*r**(2*(k-1))
    return {t:isqrt(v.numerator//v.denominator)+1 for t,v in p.items()}

S=10**18
K=17
R=F('.28')**2
tail=184*(8*R)**K
target=F('.02')

def sqrtup(x):
    if x<0:raise ArithmeticError(x)
    return isqrt(x.numerator*S*S//x.denominator)+1
def root(x):return F(sqrtup(x),S)

def init():
    global monomials
    p=cauch(K,S,R)
    monomials=[]
    for (a,b,e,f),v in p.items():
        t=min(a,b)
        monomials.append((a-t,b-t,e,f,t,v*S**(9-a-b-e-f+t)))
    print('terms',len(monomials),flush=True)
def H(w,E,O,J,R2):
    x,y,z,q,u=([sqrtup(t)**j for j in range(10)] for t in (w,E,O,J,R2))
    return F(sum(v*x[a]*y[b]*z[e]*q[f]*u[t] for a,b,e,f,t,v in monomials),S**10)
def decay(x):
    return 1/sum(x**j/fac(j) for j in range(9))

def box(m,n,l,w,y,D,p,q):
    # m..n=max coefficient, l..w=level one, y..D=even, p..q=conditional level two.
    m2=m*m; n2=n*n
    l=max(l,m2)
    w=min(w,1-y)
    if l>w:return None
    D=min(D,1-l)
    if m>=F('.5'):D=min(D,2*(1-n+n2-l))
    if D<y:return None
    O=1-l-y; E=D*q; J=D*(1-p)
    low=max(0,l-n2)
    b=min(n,1-m)
    dist=max(0,min(1,(F('.5')-b)/b))
    C=F('.75')-l-F('.43')*y
    if n>F('.5'):C+=(n-F('.5'))*(1-F('1.4')*(n-F('.5'))**2)*decay(F('4.9')*low)
    if dist>0:C-=max(0,1-decay(F('19.6')*dist**2*low)-2*D)/F(50)
    if C<0:return None
    M=min(C,C*root(3*D))
    G=min(5*w*E,(root(C)+2*root(w*J))**2,w*E+2*M)
    R2=min(w*E,max(min(G,w*E+M)/3,M/2))
    T=2*(w*w-m2*m2)
    U=min(C,root(T*E),root(w*M))
    h=w-m2
    V=min(root(E*(72*w*w*h*h+(6*w-4*m2)**2*4*m2*h)),
          (6*w-4*m2)*U+4*n2*root(w*M))
    A=36*E+252*U+126*(w*w+T)
    s=min(w,max(l,F('.5')))
    Z=root(s*(1-s)*(T+J))-T
    B=36*O+168*E*root(2*E)+504*(Z-U)+756*G+630*V+84*(15*w**3-(30*w-16*m2)*m2*m2)
    P=5040*(max(max(low,2*l/3)*Z,max(h,2*w/3)*Z)+min(w/3,n2)*root(6*h*h*(w+2*m2)*O))
    x=(A-126)*R
    x2=x+(B-84)*R**2
    base=36*(1-w)-tail
    first=base-max(0,x,x2)
    if first<target:return first
    return min(first,base-x2-(P-9)*R**3-H(w,E,O,J,R2))

def check(m,n):
    stack=[(F(0),F('.75'),F(0),F(1),F(0),F(1),0)]
    least=F(100); accepted=skipped=0
    while stack:
        l,w,y,D,p,q,d=stack.pop()
        margin=box(m,n,l,w,y,D,p,q)
        if margin is None:skipped+=1
        elif margin>=target:
            accepted+=1
            least=min(least,margin)
        elif d>=30:
            print('FAIL',*[float(t) for t in (m,n,l,w,y,D,p,q,margin)],flush=True)
            return False
        elif D*(q-p)>max(6*(w-l),3*(D-y)):
            mid=(p+q)/2
            stack.extend([(l,w,y,D,p,mid,d+1),(l,w,y,D,mid,q,d+1)])
        elif 2*(w-l)>=D-y:
            mid=(l+w)/2
            stack.extend([(l,mid,y,D,p,q,d+1),(mid,w,y,D,p,q,d+1)])
        else:
            mid=(y+D)/2
            stack.extend([(l,w,y,mid,p,q,d+1),(l,w,mid,D,p,q,d+1)])
    print(m,n,accepted,skipped,'floor of margin times 10000',least*10000//1,flush=True)
    return True

if __name__=='__main__':
    init()
    edges=list(map(F,'0 .30 .36 .4 .425 .45 .475 .5 .525 .55 .575 .60 .625 .65 .675 .69 .705 .72'.split()))
    result=[check(m,n) for m,n in zip(edges,edges[1:])]
    if not all(result): raise ArithmeticError('unproved')
    print('All checks passed.')
