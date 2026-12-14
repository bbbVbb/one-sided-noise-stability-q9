# Rational certificate for the ordered-slice perturbation theorem (Python 3.10+).
from math import comb, isqrt
from fractions import Fraction as F
import sys
if not __debug__: raise RuntimeError('Run with assertions')
D = 10**12
def up(n,b=D): return -(-n//b)
def downp(x,k): return x**k//D**(k-1)
def upp(x,k): return up(x**k,D**(k-1))
def hc_power(x,n,d):
    # upper bound for (x/D)^(n/d), scaled D
    assert 0<x<=D and n>0 and d>0
    i,r=divmod(n,d)
    y=upp(x,i) if i else D
    for _ in range(24):
        if r==0:break
        x=1+isqrt(x*D-1)
        b,r=divmod(2*r,d)
        if b:y=up(y*x)
    return y

masks=[s for s in (1,2,3,6,7,14,15)]
zeros=(0,1,2,4)
def sets(s):return [v for i,v in enumerate(zeros) if s>>i&1]
def Avals(a):
    b=2*D
    p=D-a
    return [3*p*p*b-2*p**3,2*p*b*b-3*p*p*b+2*p**3,
            b**3-2*p*b*b+3*p*p*b-2*p**3,b**3-3*p*p*b+2*p**3]
def core(a):
    # (8 times the gap)*den
    p,q=D-a,D+a
    A=Avals(a)
    return 4*(p**9+q**9)*(2*D)**18-sum(comb(3,i)*A[i]**9 for i in range(4))
def single(l,h,t):
    # endpoints and t=4d scaled D; lower bound 8*Delta_9 scaled D
    den=(2*D)**3
    al,ah=Avals(l),Avals(h)
    Alo=[min(u,v)*D//den for u,v in zip(al,ah)]
    Ahi=[up(max(u,v)*D,den) for u,v in zip(al,ah)]
    assert all(a>0 for a in Alo)
    # dictator at left, majority at right
    gap=(4*((D-l)**9+(D+l)**9)*(2*D)**18-sum(comb(3,i)*ah[i]**9 for i in range(4)))*D//den**9
    if gap<=0:return gap
    kl=[(D-h)**j*(D+l)**(3-j)*D//den for j in range(4)]
    kh=[up((D-l)**j*(D+h)**(3-j)*D,den) for j in range(4)]
    U=[[0]+[hc_power(up(t,n),j*D*D,D*D+(j-1)*h*h) for j in range(1,10)] for n in range(1,5)]
    def kernel(x,s,K):return sum(K[(x^y).bit_count()] for y in sets(s))
    # A tangent is valid at every z in [0,1]; choice affects sharpness only.
    c=min(7*D//10,max(0,4*((l+h)//2-45*D//100)))
    def tangent(x):
        A=Ahi[x.bit_count()]
        S=kernel(7-x,14,kh); J=kernel(7-x,15,kh)
        w=(D-c)*S*S*U[2][2]+c*J*J*U[3][2]
        b=(D-c)*S*up(t,3)+c*J*up(t,4)
        z=min(D,w*D//(b*A))
        r=D-z
        # scaled by D^8; f(z) = sum_{i=0}^8 (1-z)^i
        f=sum(r**i*D**(8-i) for i in range(9))
        u=sum(i*r**(i-1)*D**(8-i) for i in range(1,9))
        return f+z*u,D*u
    tang=[tangent(x) for x in range(8)]
    H=[];L=[]
    for s in masks:
        n=s.bit_count()
        gain=loss=0
        for x in range(8):
            k=x.bit_count(); A=Ahi[k]
            G=kernel(x,s,kh)
            gain+=sum(comb(9,j)*A**(9-j)*G**j*U[n-1][j] for j in range(1,10))
            J=kernel(7-x,s,kl); R=kernel(7-x,s,kh)
            f,u=tang[x]
            loss+=Alo[k]**8*J*(t//n)*f-A**7*R**2*U[n-1][2]*u
        H.append(up(gain,D**9)); L.append(loss//D**17)
    return gap-max(0,max(H)-min(L))
def prove(l,h,d,goal=1):
    l,h,t=[D*F(str(x)) for x in (l,h,4*F(str(d)))]
    assert l.denominator==h.denominator==t.denominator==1 and 0<l<h<D and 0<t<=D
    todo=[(int(l),int(h))]; leaves=0; lower=D
    while todo:
        a,b=todo.pop()
        val=single(a,b,int(t))
        if val>8*goal*10**6:
            leaves+=1; lower=min(val,lower)
        else:
            assert b-a>100, (a,b,val)
            m=(a+b)//2
            todo.extend([(a,m),(m,b)])
    print('a',l/D,h/D,'radius',t/(4*D),'leaves',leaves,'minimum lower bound x 10^12',lower//8,flush=True)
if __name__=='__main__':
    if len(sys.argv)==4:prove(*sys.argv[1:])
    else:
        for l,h,d in [('.25','.30','.070'),('.30','.37','.075'),('.37','.50','.080'),('.50','.60','.085'),('.60','.70','.090'),('.70','.95','.10')]:
            prove(l,h,d)
