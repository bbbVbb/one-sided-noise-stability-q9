"""Rational high-correlation proof. Python 3.10+ standard library."""
import json
from pathlib import Path
from poly import Q,comb,add,mul,mon,proof,require,factorial,lru_cache

ROOT=Path(__file__).resolve().parent
DEN=10**7
BONUS=Q(19,25)
# lower and upper maximal coefficient, certified z (1e-4), active threshold
CASES=[(0,11,6320,60),(11,16,6180,70),(16,20,5950,75),(20,24,5730,75),
       (24,28,5490,80),(28,31,5290,80),(31,35,5030,80),(35,40,4900,80),
       (40,50,4800,80),(50,72,4516,80)]
CUTS=[Q(t,100) for t in (-95,-85,15,25,35,45,55,65,70,75,80,85,90,95)]

def read(name):
    def ok(x):
        return type(x) is int or (type(x) is list and all(map(ok,x)))
    z=json.loads((ROOT/name).read_bytes())
    require(ok(z),name)
    return z

def texp(z,n):
    return sum(z**j/factorial(j) for j in range(n+1))

@lru_cache(None)
def cosines():
    # Grid x=i/1000 through 3.2. Return approximations at scale 10^24.
    N=1000
    V=10**24
    coeff=[(-1)**j*(factorial(40)//factorial(2*j))*N**(40-2*j) for j in range(21)]
    den=factorial(40)*N**40
    require(Q(16,5)**42/factorial(42)*V < 1)
    out=[]
    for i in range(3201):
        x=0
        for t in reversed(coeff):
            x=x*i*i+t
        v=x*V//den
        require(abs(v)<=V)
        row=[V,v]
        for j in range(2,23):
            row.append((2*v*row[-1])//V-row[-2])
        out.append(row)
    return out

def trig(row):
    M,l,h,z,params,series=row
    A,d,a,b,t=[Q(i,DEN) for i in params]
    m=Q(M,100)
    w0=Q(l,100)
    require(0<m<=Q(2,5) and 0<=b<=1 and t>=0 and A>0)
    require(A+d-2>=t and 6*(A+d-2)>=A)
    if b<1:
        require(w0>=4*m*m and (b+BONUS)*t*(w0-4*m*m)>=(1-b)*(b+BONUS+4*w0*t))
    # Cosine majorants on the line.
    for j,i,g in series:
        require(1<=j<=22 and g>=0 and j*M<314)
    curvature=2*(A+d-2)+sum(Q(abs(i)*j*j,DEN) for j,i,g in series)
    err=curvature/(8*10**6)+sum(Q(abs(i)*5**j,DEN*10**24) for j,i,g in series)
    G=10**24
    B=10**6
    xA,xd,xa,xb,xt=params
    penalty=-(int((-err*DEN*G*B)//1))
    for x,C in enumerate(cosines()):
        y=(xA+xd-2*DEN)*x*x+xa*B-max(xb*B+xt*x*x,xA*x*1000)
        r=y*G+B*sum(i*C[j] for j,i,g in series)
        require(r>=penalty,'cosine majorant',M,l,x,r,penalty)
    # Exponential majorants for mean cosine. Use w grid of mesh 1/5000.
    n=5000
    width=n*(h-l)//100
    first=n*l//100
    U=10**23
    # alpha + delta*w uses the larger endpoint in each cell
    value=[(xa*n+xd*(first+i+int(xd>0)))*U for i in range(width)]
    for j,c,g in series:
        g=Q(g,1000)
        positive=c>0 or j*M>157
        x=j*m
        if positive:
            require(g<=Q(j*j,2))
        if not positive or j*M>157:
            y=g*m*m
            lower=sum((-1)**k*x**(2*k)/factorial(2*k) for k in range(16))
            require(y<42)
            elo=texp(y,40)
            ehi=elo+y**41/factorial(41)/(1-y/42)
            if positive:
                require(lower*ehi>=-1,'endpoint upper cos',M,j)
            else:
                require(lower*elo>=1,'endpoint lower cos',M,j)
        # Directed step and repeated multiplication by exp(-g/n)
        arg=g/n
        require(arg<=1)
        k=texp(-arg,14 if positive else 15)
        step=-((-k*U)//1) if positive else (k*U)//1
        require(0<=step<=U)
        val=U
        for i in range(first+int(not positive)):
            val=(val*step+(U-1 if positive else 0))//U
        signed=(abs(c) if positive else c)*n
        for i in range(width):
            value[i]+=signed*val
            val=(val*step+(U-1 if positive else 0))//U
    require(max(value)<=((2000-z)*DEN//1000)*n*U,'expected cos',M,l,z)
    return M,l,h,10*z

def spectral():
    require(Q('3.1415')<4*sum(Q((-1)**k,(2*k+1)*q**(2*k+1)) for q in (2,3) for k in range(10)))
    p=[Q('-.52')*(-1)**(i//2)*Q('3.1415')**i/factorial(i) if i%2==0 else Q(0) for i in range(41)]
    proof(add([Q('1.52'),-4,2],p),Q(0),Q(3))
    rows=list(map(trig,read('trig.json')))
    edge=0
    for l,h,z,_ in CASES:
        require(l==edge and l<h and 0<z<=6600)
        edge=h
        if h<=40:
            for i in range(34,75):
                require(100*(99-i)>=z or any(M>=h and a<=i<b and val>=z for M,a,b,val in rows),'spectral gap',h,i,z)
        elif h<=50:
            require(z<=4800)
        else:
            require(l>=50 and h<=72 and z<=4516)
    require(edge==72)
    print('spectral restrictions passed',len(rows),'trig rows')

def verify(row):
    left,right,Z,M,select,params=row
    lo,hi,z,m,sel=Q(left,10000),Q(right,10000),Q(Z,10000),Q(M,100),Q(select,100)
    C,d,A,H,V,T,L,F,*lam=[Q(v,DEN) for v in params]
    R=Q('576.1')
    c=Q(427)
    large=1-lo*lo
    small=1-hi*hi
    require(len(lam)==len(CUTS) and min(lam)>=0 and min(C,d,H,V,T,L)>0)
    require(0<lo<hi<=1 and R-c*large>L and large<=Q('.04'))
    require(432-120*large>=c)
    gain=sum(v*(1-t*t)*m/2 for t,v in zip(CUTS,lam) if abs(t)<=sel)
    loss=sum(v*(3-t*t)/2 for t,v in zip(CUTS,lam) if abs(t)<=sel and m>0)
    U=L+2*(R-L)/z
    W=2*c/z
    def point(r,b,h,l,u):
        phi=[-F,0,F]
        for t,v in zip(CUTS,lam):
            phi=add(phi,mul(-v*(1-t)**2/2,[1,1]))
            if l>=t:
                phi=add(phi,mul(v,[-t,1],[-t,1]))
        dphi=[(j+1)*p for j,p in enumerate(phi[1:])]
        y=[h,0,-h]
        J=add(phi,mul(V,[-b,1]))
        p=add([256*(1+b)-C+d-A*b,A-d*b,C],[-comb(9,j) for j in range(10)],mul(H,y),
              mul(1-r,[0,1],phi),mul(-r,1-h,[1,0,-1],dphi),mul(-1/(4*T),J,J))
        return proof(p,l,u)
    npt=sum(point(r,b,h,l,u) for r in [lo*lo,hi*hi] for b in [-1,1] for h in [0,1]
            for l,u in zip([Q(-1)]+CUTS,CUTS+[Q(1)]))
    S=[1,0,-1]
    D=add([d],mul(loss,S))
    B=add([C-H],mul(-1,D))
    nsp=0
    for n,weight in [(1,0),(2,1),(3,2),(4,2+BONUS)]:
        k=n-1
        q=add(mul(B,[int(i%2==0) for i in range(2*n-1)]),mon(2*k,n*H),mul(-T*k*k,S,mon(2*n)),
              mon(n,k*V),mon(2*n,-k*V),[gain-L-weight*(R-L)/z],mul(weight*c/z,S))
        p=add(mul([1,1],q),mul(D,mon(n),[1]*n))
        nsp+=proof(p,lo,hi)
    cutoff=Q('.15')
    require(C-d-H-loss*large>0)
    t0=(C-(d+loss*large)/2)*(1-cutoff)-T*cutoff
    require(t0>0 and 5*t0+gain>U)
    ntail=0
    def bound(l,h,depth=0):
        tangent=(l+h)/2
        try:
            count=0
            for s in (l,h):
                D=d+loss*s
                B=C-H-D
                e=B+s*(gain-U+2*W*tangent)-W*tangent*tangent
                require(e>0,'tail leading')
                ex=[Q(1,factorial(i)) for i in range(25)]
                diff=[Q(0)]+[Q(1,2**i*factorial(i)) for i in range(1,25)]
                plus=[-s,1-s/2]
                minus=[-s,1-Q('.51')*s]
                p=add(mul(e,ex),mul(add([D],mul(V,minus)),diff),[-B,H*(1+s/2)],mul(-T,plus,plus))
                count+=proof(p,cutoff,Q(5))+proof(p,Q(5),None)
            return count
        except ValueError:
            if depth>=10:raise
            return bound(l,tangent,depth+1)+bound(tangent,h,depth+1)
    ntail=bound(small,large)
    print('row',left,right,M,'leaves',npt,nsp,ntail)

def main():
    spectral()
    last=9900
    for start,end in [(9900,9920),(9920,10000)]:
        rows=read(f'band{start}.json')
        require(last==start and len(rows)==len(CASES))
        for row,(m,M,z,sel) in zip(rows,CASES):
            require(row[:5]==[start,end,z,m,sel])
            verify(row)
        last=end
    require(last==10000)
    print('high nine passed')

if __name__=='__main__':
    main()
