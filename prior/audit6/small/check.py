"""Exact finite checks for the small-singleton spectral lemma. Python 3.10+."""
from fractions import Fraction as Q
from math import comb,factorial,lcm
from functools import lru_cache
if not __debug__:raise RuntimeError("Use assertions.")
PI=Q("3.1415")
def expneg(x):
    assert x>=0
    return 1/sum(x**i/factorial(i) for i in range(31))
def coslo(x):
    assert 0<=x<=PI
    return sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(14))
def majsum(k):
    return Q(k*comb(k-1,(k-1)//2),2**(k-1))
def product_bounds(m,l,h,f,S5=None):
    assert m>0 and l>0 and l<=h<=Q(".75") and 0<f*m<=PI
    a=PI/(2*f)
    up=expneg(f*f*l/2)
    if m<=a:
        # log cos(f*sqrt(x)) is concave, hence lower bounded by its chord.
        c=coslo(f*m)
        assert c>0
        q=h/(m*m)
        # Round the exponent up to a multiple of 1/1000. Since c<1, this
        # gives a lower bound. Test candidates by exact integer powers.
        q=Q(-(-q.numerator*1000//q.denominator),1000)
        scale=10**8
        v=c.numerator**q.numerator*scale**q.denominator//c.denominator**q.numerator
        left,right=0,scale+1
        while right-left>1:
            j=(left+right)//2
            if j**q.denominator<=v:left=j
            else:right=j
        assert left**q.denominator<=v
        return Q(left,scale),up
    low=Q(0)
    for k in range(1,int(h/(a*a))+1):
        s=min(k*m,majsum(k))
        if k==5 and S5 is not None:s=min(s,S5)
        if k*a>=s:continue
        v=min(k*m*m,(m+a)*s-k*m*a)
        c=max(0,-coslo(f*s/k))
        y=c**k*expneg(f*f*max(0,l-v)/2)
        if k%2:low=min(low,-y)
        else:up=max(up,y)
    return low,up

def bern(coeff):
    n=len(coeff)-1
    d=lcm(*(c.denominator*comb(n,j) for j,c in enumerate(coeff)))
    b=[int(v*d/comb(n,j)) for j,v in enumerate(coeff)]
    return [sum(comb(i,j)*b[j] for j in range(i+1)) for i in range(n+1)]

def check_positive(v,depth=0):
    if min(v)>=0:return 1
    assert depth<35 and min(v[0],v[-1])>=0,("failed positivity",depth)
    low,high=[],[]
    while v:
        low.append(v[0]<<(len(v)-1))
        high.append(v[-1]<<(len(v)-1))
        v=[a+b for a,b in zip(v,v[1:])]
    return check_positive(low,depth+1)+check_positive(high[::-1],depth+1)

def point(C,A,H,terms):
    assert C>0 and A>1 and H>=0
    # x=4v on [0,4]. Beyond x=4 use absolute values of cosines.
    X=Q(4)
    cost=sum(abs(c) for f,c in terms)
    assert 2*(A-1)*X>A
    # Two Taylor truncations valid for all nonnegative x.
    J=int(4*max(f for f,_ in terms))+12
    J+=1-J%2
    coeff=[Q(0)]*(2*J+1)
    for f,c in terms:
        y=Q(1)
        for j in range(J+int(c>0)):
            coeff[2*j]+=c*y
            y*=-(f*X)**2/((2*j+1)*(2*j+2))
    coeff[0]+=C
    coeff[2]+=(A-1)*X*X
    leaves=[]
    for o in (0,1):
        assert C+(A-1)*X*X-A*o*X-H*(1-o)>cost
        p=coeff[:]
        p[0]-=H*(1-o)
        p[1]-=A*o*X
        leaves.append(check_positive(bern(p)))
    return leaves

def case(title,m,l,h,H,C,A,terms,target,S5=None):
    m,l,h,H,C,A,target=map(Q,(m,l,h,H,C,A,target))
    terms=[(Q(f),Q(c)) for f,c in terms]
    print(title, "m <=",m,"w window",l,h)
    leaves=point(C,A,H,terms)
    cost=C
    den=10**8
    for f,c in terms:
        low,high=product_bounds(m,l,h,f,S5)
        low=Q(low*den//1,den)
        high=-Q((-high*den)//1,den)
        cost+=c*(high if c>0 else low)
        print(" frequency",f,"bounds",low,high)
    print(" leaves",leaves,"upper",cost,"target",target,"slack",target-cost,flush=True)
    assert cost<target

def check_maj5():
    # Angular support and the entropy cost at distance d<=.1.
    assert 4*sum((Q(-1)**i*(Q(1,2)**(2*i+1)+Q(1,3)**(2*i+1))/(2*i+1))
                 for i in range(10))>PI
    assert expneg(Q(15,4))<Q(1,40)
    assert majsum(5)==Q(15,8) and 5*Q(3,8)**2==Q(45,64)
    case("MAJ5", ".42",Q(45,64),".75",".25",".69565","1.80673",
         [("3","-.350303"),("3.2","-.186995"),("4",".381855"),("4.6","-.268477"),("7.4","-.021642")],
         ".702",Q("1.775"))

if __name__=="__main__":
    check_maj5()
    print("PASS")
