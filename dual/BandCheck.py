"""Separate cost extrema and formal-gradient checks for both m>=.5 extensions."""
from pathlib import Path
from fractions import Fraction as F
from math import comb
import sys,json
root=Path(__file__).resolve().parent.parent
src=root/'nearjoint'
sys.path.insert(0,str(src))
import verify9 as v
S=10**9
def check(cond,*args):
    if not cond:raise ArithmeticError(args)
def price(p,d0,d):
    u=d0-d
    z=(p[63]+2*p[64]+p[65])*d*d+2*(p[68]+p[69])*u*d
    for o in (0,31):
        raw=[1,d,d,d*d,d*d,u,d*u,d*u,0,0,d*(1-d),d/2,u*u,d/2,d*d]
        z+=sum(p[o+i]*m for i,m in enumerate(raw))
    return z
def qmax(f,l,h):
    b,m,e=map(f,(l,(l+h)/2,h))
    u=2*(b+e-2*m);v0=e-b-u
    best=max(b,e)
    if u<0 and 0< -v0/(2*u)<1:best=max(best,b-v0*v0/(4*u))
    return best
def psd(z,a,n,E):
    z=list(z)+[0]*(92-len(z))
    alpha=a**n;beta=(n-1)*alpha
    A,B=[z[o+10]+(z[o+11] if n==1 else 0)+(n%2)*z[o+13]-F(-82,100)**n*z[o+14]
       -z[o+3]*alpha-z[o+4]*alpha*alpha-z[o+6]*beta-z[o+7]*alpha*beta
       -n*z[o+8]*alpha**2-z[o+12]*beta**2+E for o in (0,31)]
    C=-(z[63]*alpha**2+2*z[64]*alpha+z[65]+2*z[68]*alpha*beta+2*z[69]*beta)
    if n in (1,3):
        W=sum(z[88:]) if n==3 else z[78]+sum(6*F(i,100)**2*F(4475,10000)**2*u for i,u in zip((15,20,25,30),z[88:]))
        # Build corrections by evaluating at (u,v)=(1,0),(0,1),(1,1).
        def adjust(u,v):
            return W*(u-v)**2+((u-v)*(u*(z[72]+a*z[74])+v*(z[73]+a*z[75])) if n==1 else 0)
        A-=adjust(1,0);B-=adjust(0,1)
        C+=adjust(1,0)+adjust(0,1)-adjust(1,1)
    check(A>=0 and B>=0 and 4*A*B>=C*C,'PSD failed',a,n)
def bands():
    rows=json.loads((root/'rev9'/'Band.json').read_text())
    edge=8000;count=0;mins=[]
    for l,h,x,y,b,p,q in rows:
        check(x==edge and l==150 and h==250 and b==225 and x<y<=9450)
        edge=y
        check(p[66]==q[66]==0 and len(p)==len(q)==71)
        for z in (p,q):
            m=qmax(lambda d: price(z,F(b,1000),d),F(l,1000),F(h,1000))
            D=-m*128*F(10000+x,20000)**9/S
            check(D>=F(1,1000));mins.append((D,x,y))
        for f in [F(0),F(1),F(2,9),F(3,5),F(7,11)]:
            z=[j+f*(k-j) for j,k in zip(p,q)]
            a=(x+f*(y-x))/10000
            for n in [*range(1,81),100,150,200,300,500,750]:
                psd(z,a,n,0);count+=1
    check(edge==9450)
    print('Band direct PSD checks',count,'smallest normalized budget',float(min(mins)[0]),'box',min(mins)[1:])
if __name__=='__main__':bands()
