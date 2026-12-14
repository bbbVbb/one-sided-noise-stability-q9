"""Independent rational checks of FirstLevel and adjacent/Ceiling.
No imports from the two original verifiers. Run python -B -O Audit.py.
"""
from fractions import Fraction as F
from math import factorial as fac,comb,isqrt
from pathlib import Path
from hashlib import sha256
home=Path(__file__).resolve().parent
def need(t,*reason):
    if not t:raise ArithmeticError(*reason)
def ceil(x):return -( (-x.numerator)//x.denominator)
def root_upper(x,d=10**12):
    return F(1+isqrt(x.numerator*d*d//x.denominator),d)
def atan(m,n):
    return sum(F((-1)**i,(2*i+1)*m**(2*i+1)) for i in range(n))
def exp_upper_negative(x):
    # Reciprocal of a positive Taylor lower bound, Horner evaluation.
    z=F(1)
    for j in reversed(range(1,33)):
        z=1+z*x/j
    return 1/z
def zeta_upper(k,n=100):
    return sum(F(1,j**k) for j in range(1,n+1))+F(1,(k-1)*n**(k-1))
def mul(f,g):
    ar=[0]*(len(f)+len(g)-1)
    for i,a in enumerate(f):
        for j,b in enumerate(g):
            ar[i+j]+=a*b
    return ar

# pi/4 = atan(1/2)+atan(1/3)
a=4*(atan(2,24)+atan(3,24))
b=4*(atan(2,25)+atan(3,25))
need(F('3.14159')<a<b<F('3.14160'))
lo=F(3141592653589,10**12)
hi=F(3141592653590,10**12)
need(lo<a<b<hi)

def bound(m):
    y=F('1.254')*m
    return (F(1,4)+y*y/8+F('.798')*y*exp_upper_negative(1/(2*y*y))
      +F('.798')*F('.858')*(2*exp_upper_negative(lo*lo/(16*y*y))/(lo*lo)
      +F('1.773')*y*(F('.08')+F('.18')*y*y)))
def first():
    need(root_upper(2/lo)<F('.798') and root_upper(hi/2)<F('1.254'))
    need(root_upper(2*exp_upper_negative(F(1)))<F('.858') and root_upper(hi)<F('1.773'))
    z=zeta_upper(3)
    need(2*z/lo**3<F('.08') and (14*z-8)/lo**3<F('.08')+F('.09')*lo**2/4)
    # tan upper polynomial: divide by z after multiplication.
    t=mul([1,F(1,3),F(1,4)],[1,F(-1,2),F(29,720)])
    for j,x in enumerate([1,F(-1,6),F(1,120)]):t[j]-=x
    need(t[:2]==[0,0] and t[2]+t[3]>0 and t[3]<0<t[4])
    print('TRIG residual',*t[2:])
    for i,coef,w in [(25,507,636938),(50,514,637906),(75,521,639551),(100,530,641921),
                     (125,539,645043),(150,549,648973),(175,560,653771),(200,572,659501),
                     (225,586,666287),(250,603,674308),(275,625,683886),(300,653,695391),
                     (320,682,706458),(350,734,726536)]:
        M=F(i,1000)
        need(2*bound(M)<F(coef,1000),i,'coefficient')
        need(2/lo+F(coef,1000)*M*M<F(w,10**6),i,'weight')
    for m,x,k in [('.1','.14','.270'),('.2','.278','.292')]:
        t=bound(F(x)/F('1.254'))
        need(F(m)**2<F(x)**2*F('.52') and t<F(k))
        print('HINGE',m,x,ceil(t*10**10),'units 1e-10 PASS')
    need(F('.797886')**2*lo>2)
    print('FirstLevel 14 rows PASS')
    for m in (F('.1'),F('.2'),F('.2001'),F('.25')):
        c=2*bound(m)
        print('M',m,'2T and w below, units 1e-9',ceil(10**9*c),ceil(10**9*(2/lo+c*m*m)))
    need(2/lo+2*bound(F('.2001'))*F('.2001')**2<F('.66'))
    m=F(comb(64,32),2**64)
    need(m<F('.1') and 65*m*m>F('.64'))
    print('Maj65 exact m and w',m,65*m*m)

def ceiling():
    W=F('.6699');B=F('.2001');rho=F(3,2)
    p=W/B**2
    d=(18-p)/2
    need(0<d<1 and lo>2*rho)
    # Integers for R((rho u)^2) * D, as polynomial in u^2.
    D=fac(10)*4**5
    R=[(-1)**k*9**k*(D//(fac(2*k)*4**k)) for k in range(6)]
    need(sum(R)>0 and R[1]+2*R[2]+4*R[4]<0)
    # Expand the six binomial-series terms first in powers of R, then
    # integrate the normalized powers (1-R^(18+2i))/u^2 separately.
    poly=[F(0)]*6
    for j in range(6):
        h=F(1,fac(j))
        for k in range(j):h*=d+k
        for i in range(j+1):poly[i]+=h*(-1)**i*comb(j,i)
    need(sum(poly)==1)
    raw=F(1)
    A=[1]
    for j in range(1,29):
        A=mul(A,R)
        if j>=18 and j%2==0:
            integ=-sum(F(x,2*k-1) for k,x in enumerate(A) if k)/D**j
            raw+=poly[(j-18)//2]*integ
    center=2*B*raw/(lo*rho)
    small=4*B/lo**2*exp_upper_negative(p*lo**2/8)
    sides=2*B*B*root_upper(2*hi/W)/lo*(zeta_upper(2)/lo**2+F(44,9)*zeta_upper(4)/(lo**4*p))
    total=center+small+sides
    print('Ceiling central, gap, sides, total below, units 1e-12',
          *(ceil(v*10**12) for v in (center,small,sides,total)))
    need(center>0 and total<F('.6697')<W)
    print('Ceiling PASS')

if __name__=='__main__':
    for f in (home/'FirstLevel.py',home/'FirstLevel.md',home.parents[1]/'center'/'adjacent'/'Ceiling.py'):
        if f.exists():print(f.name,sha256(f.read_bytes()).hexdigest())
    first()
    ceiling()

