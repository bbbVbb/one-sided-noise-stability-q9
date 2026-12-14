"""Check the .4285 level bound by rational translated powers and Machin's formula."""
from fractions import Fraction as Q
from math import comb,factorial
from itertools import product

def check(ok,*why):
    if not ok: raise ArithmeticError(why)

def support():
    n=70
    base=factorial(n)
    for e in range(2):
        p=[0]*(n+1)
        for j in range(36):p[2*j]=691*(-324)**j*(base//factorial(2*j))
        p[0]+=base*(-544+8727*e)
        p[1]-=base*50000*e
        p[2]+=base*25*2865
        def interval(m,d):
            # d^n P((m+u)/d), u in [0,1]
            c=[sum(p[j]*comb(j,i)*m**(j-i)*d**(n-j) for j in range(i,n+1))
               for i in range(n+1)]
            if c[0]+sum(min(0,x) for x in c[1:])>0:return 1
            check(d<2**16,'support',e,m,d)
            return interval(2*m,2*d)+interval(2*m+1,2*d)
        print('Support label',e,'translated intervals',interval(0,1))
        check(-691-544+8727*e+2865*25-50000*e>0 and 2*2865*5-10000*e>0)

def arctan(t,n):return sum((-1)**k*t**(2*k+1)/(2*k+1) for k in range(n))
def exp(t):return sum(t**k/factorial(k) for k in range(48))
def cos(t):return sum((-1)**k*t**(2*k)/factorial(2*k) for k in range(14))
pi0=16*arctan(Q(1,5),8)-4*arctan(Q(1,239),3)
C=Q('.39894229')
check(pi0>Q('3.1415926') and 2*pi0*C*C>1)

def small(ds,A,P,x,b):
    s=Q('3.6')
    check(s*s*ds[1] < A*pi0*pi0 and 6*(pi0/2)**2>s*s)
    check(exp(s*s/2)*P>1 and ((s-pi0)/2)**4<P)
    # Jensen for log(-cos z)+z^2/2 yields a bound at the mean of two negative angles.
    check(x>=Q(1,2) and b<pi0 and b*b*A>s*s*x*x*ds[1])
    check(cos(b)<0 and cos(b)**2 < exp(s*s/2-b*b)*P)
    gaps=[4*A*d-(Q('.2321')+Q('.0691')*P+Q('1.7454')*d)**2 for d in ds]
    print("Small x, A",A,"minimum slack after squaring",min(gaps))
    check(min(gaps)>0)

def auxiliary(A,hi):
    ds=[Q('.20'),hi]
    small(ds,A,Q('.12'),Q('.9'),Q('2.241'))
    b=Q('.27')
    h=Q('2.55')
    check(exp(1+h*h/2)*h*Q('.017')>3)
    gaps=[]
    for d,x in product(ds,[Q('.9'),Q(1)]):
        z=4*d*(1-x)
        U=b/2+(1-4*d*x)/(4*b)+h*z+Q('.017')
        gaps.append(A*d-2*d*d*(x*x+(1-x)**2)-U*U/16)
    check(min(gaps)>0)
    print('Auxiliary 4 corners minimum slack',min(gaps))

def gaussian(t):
    # upper bound for phi via reciprocal of positive exponential polynomial
    density=C/exp(t*t/2)
    integral=sum((-1)**j*t**(2*j+1)/(2**j*factorial(j)*(2*j+1)) for j in range(49))
    tail=Q(1,2)-C*integral
    J=(t*t+2)*density-(t*t+3)*t*tail
    check(tail>0 and J>0)
    return J

def ranges():
    ds=list(map(Q,'.15 .197 .198 .199 .20'.split()))
    xs=list(map(Q,'.89 .90 .95 .97 .98 .985 .995 .999 1'.split()))
    cells=[
        [(380,118,1155),(376,138,1095),(357,168,1017),(347,193,956),(340,213,908),(340,224,896),(336,267,808),(335,319,746)],
        [(380,118,1155),(363,136,1106),(343,167,1018),(333,192,958),(326,213,908),(322,224,889),(311,266,811),(303,319,739)],
        [(380,118,1155),(363,136,1106),(343,167,1018),(333,192,958),(326,213,908),(312,224,889),(304,266,811),(301,319,739)]]
    cells.insert(1,cells[1])
    return ds,xs,cells

def large():
    ds,xs,cells=ranges()
    gaps=[]
    for i,j in product(range(len(ds)-1),range(len(xs)-1)):
        b0,t0,v0=cells[i][j]
        b,t,v=Q(b0,1000),Q(t0,100),Q(v0,1000)
        J=gaussian(t)
        c=Q('.46') if 1-4*ds[i]*xs[j]<=Q('.22') and 1-4*ds[i+1]>=Q('.20') else Q('.5')
        if 1-4*ds[i]*xs[j]<=Q('.21') and 1-4*ds[i+1]>=Q('.20'):c=Q('.45')
        for d,x in product(ds[i:i+2],xs[j:j+2]):
            z=4*d*(1-x)
            U=b/2+c*(1-4*d*x)/(2*b)+t*z+sum(J/(3*u*u) for u in (v,v,2*v))+2*v*z/3
            gap=Q('.4285')*d-2*d*d*(x*x+(1-x)**2)-U*U/16
            gaps.append((gap,d,x,i,j))
    gap,*location=min(gaps)
    check(gap>Q('.000026'))
    print("Gaussian corners",len(gaps),"slack x 10^9 rounded down",int(gap*10**9),"at",location)

if __name__=='__main__':
    support()
    small([Q('.15'),Q('.20')],Q('.4285'),Q('.0623'),Q('.89'),Q('2.189'))
    auxiliary(Q('.46'),Q('.22'))
    auxiliary(Q('.45'),Q('.21'))
    large()
    print('PASS .4285')

