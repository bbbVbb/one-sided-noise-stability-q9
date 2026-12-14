"""Compare every new point coefficient with direct symbolic expansion in six variables."""
from fractions import Fraction as Q
from pathlib import Path
from math import comb as C
from functools import lru_cache
import sys,json
from price40 import check,need
src=Path(__file__).resolve().parent.parent/"nearjoint"
sys.path.insert(0,str(src))
import verify40 as prod

zero=(0,)*6
class P:
    def __init__(self,data):
        self.d=data if type(data) is dict else {zero:data}
    def __neg__(self):return P({k:-v for k,v in self.d.items()})
    def __sub__(self,r):return self+-r
    def __rsub__(self,r):return r+(-self)
    def __add__(self,r):
        if not isinstance(r,P):r=P(r)
        out=self.d.copy()
        for k,v in r.d.items():
            out[k]=out.get(k,0)+v
        return P(out)
    __radd__=__add__
    def __mul__(self,r):
        if not isinstance(r,P):r=P(r)
        out={}
        for k,v in self.d.items():
            for i,j in r.d.items():
                s=tuple(a+b for a,b in zip(k,i))
                out[s]=out.get(s,0)+v*j
        return P(out)
    __rmul__=__mul__
    def __pow__(self,n):
        t=P(1)
        for k in range(n):t=t*self
        return t

def var(i):
    return P({tuple(int(i==j) for j in range(6)):1})
a,K,H,L,J,G=(var(i) for i in range(6))
r=a*a;t=1-r
coords=(L,L*K,L*H,L*K*K,L*K*H,L*H*H,L**2,L**2*K,L**2*H,L**3,L**3*K,L**3*H,L**4,
        L*J,L*J*K,L*J*H,L*G,L*G*K,L*G*H,L*L*J,L*L*G)
cols={next(iter(f.d))[1:]:j for j,f in enumerate(coords)}

@lru_cache(64)
def rows(d,C0,k,l):
    Y=((k-d,l-d),(K-d,H-d),(J,G))
    u=[L,L*k,L*l,L*K,L*H,L*J,L*G,L**2,L**2*(K-r*k-t*d),L**2*(H-r*l-t*d),
       L**2*(J-K+d),L**2*(G-H+d),L**3,L**3*(K-H-a**3*(k-l))-a*t*L**4,L**4,0,0]
    for c in (Q(i,40) for i in range(5,17)):
        u.append((2*c-C0*c*c)*L**4-2*c*(k-l)*L**3)
    w1=(1,a,0)
    w2=(1,r,r)
    for i,j in ((0,1),(0,2),(1,1),(1,2)):
        for p in range(2):
            for q in range(2):
                if i==j and q<p:continue
                corr=w1[i]*w2[j]*(-1)**p*Y[0][q]+w1[j]*w2[i]*(-1)**q*Y[0][p]
                u.append(L*Y[i][p]*Y[j][q]-Q(1,2)*L*L*corr)
    need(len(u)==44,len(u))
    return [f.d if type(f) is P else {} for f in u]

def rep(w,R):
    v=[{} for _ in coords]
    for m,f in zip(w[71:],R):
        for e,c in f.items():
            i=e[0]
            if not m*c:continue
            j=cols[e[1:]]
            v[j][i]=v[j].get(i,0)+m*c
    return v

@lru_cache(128)
def weights(x,y):
    # Normalized Bernstein controls of (1-a^2) * B_0 * a^i times one endpoint weight.
    # Use integer powers of a, even coefficients in B_0.
    def coeff(n):return (2*C(9,n) if 0<=n<=9 and n%2==0 else 0)
    @lru_cache(None)
    def powcoef(i,j):
        return sum(C(i,h)*x**(i-h)*y**h*C(13-i,j-h) for h in range(i+1) if 0<=j-h<=13-i)*10000**(13-i)
    def part(i,j):
        return sum((coeff(n)-coeff(n-2))*powcoef(i+n,j) for n in range(0,11,2))
    v=[]
    for j in range(15):
        u=[[part(i,j-b) for i in range(4)] for b in (0,1)]
        den=(u[0][0]+u[1][0])*10**9
        need(den>0,den)
        v.append((u,den))
    return v

def compare(r):
    l,h,x,y,d0,lo,hi,mode,w,v=r
    bound,_=check(r)
    d,l,h,lo,hi=[Q(z,1000) for z in [d0,l,h,lo,hi]]
    need(prod.margin(w,v,x,y,d,l,h,lo,hi,mode)==bound,"margin mismatch")
    C0=Q(9,5) if mode==2 else 2*(hi-(1-2*h)**2)
    out=prod.tailparams(x,y,w,v,d,C0)
    ct=0
    for k in [0,1]:
        for l0 in [0,1]:
            R=rows(d,C0,k,l0)
            A=[rep(t,R) for t in (w,v)]
            for j,(u,den) in enumerate(weights(x,y)):
                for z in range(len(coords)):
                    num=sum(c*u[b][i] for b in (0,1) for i,c in A[b][z].items())
                    got=int(out[k][l0][0,z,j,0,0])
                    expect=(2**23*num)//den
                    need(got==expect,(r[:8],k,l0,j,z,got,expect))
                    ct+=1
    return ct

def cover(L):
    # Check each of the 50 x 3800 elementary parameter cells.
    for l in range(250,300):
        intervals=[(x,y) for u,v,x,y,d,lo,hi,*_ in L if u<=l<v and lo==0 and hi>=700]
        mark=bytearray(3800)
        for x,y in intervals:
            a=max(x,4200)-4200;b=min(y,8000)-4200
            if b>a:mark[a:b]=b"1"*(b-a)
        need(0 not in mark,l)

if __name__=="__main__":
    cases=json.loads((src/"table40.json").read_text(encoding="utf-8-sig"))
    cover(cases)
    print('PASS 190000 elementary boxes',flush=True)
    print('PASS',sum(compare(row) for row in cases),'symbolic weighted coefficients and',len(cases),'price identities',flush=True)

