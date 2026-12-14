# Pure integer / rational verifier.  No third-party dependencies.
from fractions import Fraction as F
from math import comb, factorial, isqrt
from functools import lru_cache
from pathlib import Path
from itertools import product
import json,sys
if not __debug__: raise RuntimeError('assertions required')
D=10**16; GRID=128; KDEN=10**7
def ceil(x): return -((-x.numerator)//x.denominator)
def upper_root(x):return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
def ceilR(x):return F(ceil(x*D),D)
def upper_exp_neg(x):
    # x>=0
    assert x>=0
    q=ceilR(1/(1+x/2**18))
    for _ in range(18):q=ceilR(q*q)
    return q
def lower_cos(x):
    # Taylor lower support, all real x; arguments here in [0,pi].
    return sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(14))
def powlower(base,y):
    # Round y upward to a multiple of 2^-14
    if base<=0:return F(0)
    n=ceil(y*2**14)
    b=int(D*base)
    for _ in range(14): b=isqrt(D*b)
    a=D
    while n:
        if n&1:a=a*b//D
        b=b*b//D;n>>=1
    return F(a,D)
def top(k,t):
    s=F()
    for j in range((k+1)//2):
        p=min(t,F(comb(k,j),2**(k-1)))
        s+=(k-2*j)*p
        t-=p
        if t<=0:break
    return s
@lru_cache(None)
def cap(b,m,l,h,f,smax,mixed=False):
    # b largest coefficient bound. m=None for normalized unconstrained sum.
    assert l>0 and h>=l and b>0 and f>0
    pi=F(31415926,10**7)
    cut=pi/(2*f)
    if b<cut:return powlower(lower_cos(b*f),h/b**2),upper_exp_neg(f*f*l/2)
    if b>=3*cut:return -F(1),F(1)
    p,q=upper_exp_neg(f*f*l/2),F(0)
    for k in range(1,int(h/cut**2)+1):
        s=k*b
        if m!=None:
            s=min(s,top(k,1-m))
            if k>=2:s=min(s,k*(smax-m)/2)
            if mixed and k==5:s=min(s,F(246,100)-2*m)
        x=min(s/k,upper_root(h/k))
        if x<cut:continue
        a=F(1) if x*f>=pi else max(F(0),ceilR(-lower_cos(x*f)))
        z=ceilR(a**k*upper_exp_neg(f*f*max(F(0),l-k*x*x)/2))
        if k%2==1:q=max(q,z)
        else:p=max(p,z)
    return -q,p
@lru_cache(None)
def grid(f,length):
    x=f/GRID
    assert 0<x<=F(1,3)
    def tr(i):
        v=sum((-1)**j*x**(2*j+i)/factorial(2*j+i) for j in range(10))
        return int(v*D)
    C,S=tr(0),tr(1)
    a,b=D,0
    v=[a]
    for i in range(length):
        a,b=(C*a-S*b)//D,(C*b+S*a)//D
        v.append(a)
    return v
def roundrow(row):
    return [F(x,KDEN) for x in row[:-1]],[(F(k,10),F(x,KDEN)) for k,x in row[-1]]
def support(row,tail):
    # returns (B,a,lambda,constant) giving global support.
    # constant C is *computed* as the worst grid deficit plus the interpolation error
    r,terms=roundrow(row)
    B=r[0]
    if tail:
        a=r[1:]
        assert len(a)==4 and 0<=a[0]<=a[1]<=a[2]<=a[3]<=sum(a[:3])
        lines=[(F(j,2),-sum(a[:j],F())/2) for j in range(5)]
        length=12*GRID
    else:
        assert len(r)==2 and r[1]>=0 and B>1
        lines=[(F(0),r[1]),(B,F(0))]
        B-=1; a=r[1]
        length=6*GRID
    assert B>0
    err=2*B+sum(abs(x)*f*f for f,x in terms)
    # evaluate with integer denominator KDEN * D * GRID**2 * 2
    scale=KDEN*2*GRID**2*D
    w=[0]*(length+1)
    for f,x in terms:
        cc=grid(f,length)
        mul=int(scale*x/D)
        for i,v in enumerate(cc):w[i]+=mul*v
    B2=int(scale*B/GRID**2)
    v=-10**50
    for slope,inter in lines:
        g,h=int(slope*scale/GRID),int(inter*scale)
        v=max(v,max(h+(g-B2*i)*i-w[i] for i in range(length+1)))
    C=ceilR(F(v,scale)+err/(8*GRID**2)+sum(abs(x)*10*length/D for _,x in terms))
    # beyond endpoint, affine envelopes are each dominated
    R=F(length,GRID)
    for slope,inter in lines:
        if 2*B*R<slope: raise ValueError('bad tail slope')
        C=max(C,inter+slope*R-B*R*R+sum(abs(x) for _,x in terms))
    return B,a,terms,C
def evbound(C,terms,b,m,l,h,s,mixed=False):
    val=C
    for f,v in terms:
        L,H=cap(b,m,l,h,f,s,mixed)
        val+=v*(H if v>0 else L)
    return val
def first_bound(row,lo,hi,S,w):
    B,H,t,C=support(row,False)
    return evbound(C,t,min(hi,1-lo),lo,w-hi**2,1-lo**2,S,F(617,1000)<=lo<=hi<=F(62,100) and w>=F(7,10))+max(u**2-u*H for u in [lo,hi])
def corner(s,m,j):
    b=(1-j)*(s-m)/2+j*min(m,1-m)
    return (m,b,s-m-b)
def vertices(box):
    return [corner(s,m,j) for s,m,j in product(*box)]
def cutok(cut,vs,w):
    if cut==1:return True
    return any(all(v[k]**2<=cut**2*(w-v[0]) for v in [(m*m+b*b+c*c,c,F(3,2)-m-b-c) for m,b,c in vs]) for k in [1,2])
def tail_bound(row,cut):
    B,a,t,C=support(row,True)
    return a,B+evbound(C,t,cut,None,F(1),F(1),None)
def at_vertex(row,m,b,c):
    a,C=row; s=m+b+c
    q=C+sum(t*(1+u-s) for t,u in zip(a,[m,b,c]))
    return m*m+b*b+c*c+max(F(),q)**2/4
def init(lo,hi,S,T):
    assert 0<lo<hi<1 and 1<S<T<F(3,2) and hi<2-T
    if lo<F(1,2)<hi:
        return init(lo,F(1,2),S,T)+init(F(1,2),hi,S,T)
    # extend m lower endpoint to lo even if s>3m (not needed, but fine)
    return [[(S,T),(lo,hi),(F(),F(1))]]
def split(box,k):
    assert k in (0,1,2)
    l,h=box[k]
    for I in [(l,(l+h)/2),((l+h)/2,h)]:
        yield box[:k]+[I]+box[k+1:]
def verify(file):
    data=json.loads(Path(file).read_text())
    lo,hi,S,T,w=[F(x,10000) for x in data['bounds']]
    assert F(0)<w<1
    u=lo; first=F(0)
    for k,row in data['first']:
        v=F(k,100000)
        assert u<v<=hi
        first=max(first,first_bound(row,u,v,S,w))
        assert first<w
        u=v
    assert u==hi
    rows=[(F(k,1000),tail_bound(row,F(k,1000))) for k,row in data['rows']]
    for cut,r in rows:assert 0<cut<=1
    todo=init(lo,hi,S,T)
    second=F(); count=0
    for j in data['tree']:
        b=todo.pop()
        if j==-4:
            assert b[0][0]>3*b[1][1]
            continue
        if j<0:
            todo.extend(split(b,-1-j));continue
        vs=vertices(b)
        cut,r=rows[j]
        assert cutok(cut,vs,w)
        second=max(second,max(at_vertex(r,*v) for v in vs))
        assert second<w
        count+=1
    assert not todo
    print(file,'m',lo,hi,'w',w,'s>',T,'d<',(F(3,2)-T)/2,'initial rows',len(data['first']),'tail rows',len(rows),'cells',count,'bounds x 10^8',ceil(first*10**8),ceil(second*10**8))
if __name__=='__main__':
    for i in (1,2,3,4):verify('caps%d.json'%i)



