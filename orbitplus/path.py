"""Exact spectral cap for level-6 flipplus tables with adjacent rows.

upper(path,Vmax) is per unit of residual mass. It does not include 1-w.
Vmax is a Fraction or integer in actual units. See Path.md.
"""
from math import isqrt
from fractions import Fraction as F
from pathlib import Path
import json
import re

def require(x,msg):
    if not x:
        raise ValueError(msg)

FREE=set("u v A B P Q Z2 Zu ZA ZP Z2A Z2B Z2P Z2Q Z3A ZB ZQ St G1 G-1 C1 C-1".split())
FREE.update(f"cross{i}{x}" for i in range(2) for x in "gjh")
FREE.update(f"m{i}{j}" for i in range(4) for j in range(5))
NONNEG=set("T4 S4 D LD S4t hg0.2 hg0.4 N1 N-1".split())
NONNEG.update(f"m{i}5" for i in range(4))
NONNEG.update(f"W{i},{j}" for i in (-1,1) for j in (-1,1))
NONNEG.update(f"mix{i},{j}" for i in (-1,1) for j in range(3))

def load(t):
    if isinstance(t,(Path,str)):
        def distinct(pairs):
            d=dict(pairs)
            require(len(d)==len(pairs),"duplicate field")
            return d
        t=json.loads(Path(t).read_text(encoding="utf-8-sig"),object_pairs_hook=distinct)
    for name in ("order","level","a","m","w","unit","scale"):
        require(type(t[name]) is int,name+" must be an integer")
    require(t["order"]==9 and t["level"]==6 and t["unit"]==1000,"wrong table format")
    require(t["scale"]>0 and 400<=t["a"]<1000,"scale or a")
    require(0<=t["m"]<=1000 and t["m"]**2<=1000*t["w"]<=10**6,"m or w")
    p=t["multipliers"]
    require(type(p) is dict,"multipliers")
    adj=t.get("adjacent",0)
    require(type(adj) is int and adj in (0,1),"unknown adjacent model")
    for key,c in p.items():
        require(type(c) is int and type(key) is str,"bad multiplier")
        if re.fullmatch(r"adj[0-6]",key):
            require(adj==1 or c==0,"adjacent row unexpectedly active")
            continue
        if key in FREE:
            continue
        if key not in NONNEG:
            m=re.fullmatch(r"(?:cut|grad-?1,)(-?[0-9]+(?:\.[0-9]+)?)",key)
            require(m is not None and abs(F(m[1]))<1,"unknown row "+key)
        require(c>=0,"negative multiplier "+key)
    return t

S=10**24

def ceil(z):
    return -((-z)//1)

def parameters(t,Vmax):
    a=F(t['a'],1000)
    if Vmax is None:
        Vmax=F(t['w'],1000)-F(t['m'],1000)**2
    require(type(Vmax) in (F,int) and 0<=Vmax,"nonnegative rational Vmax")
    p=t["multipliers"]
    rows=[[p.get(f"m{i}{j}",0) for j in range(6)] for i in range(4)]
    off=[p.get(f"adj{i}",0) for i in range(7)]
    hg=p.get("hg0.2",0)+p.get("hg0.4",0)
    return a,1-a*a,min(F(Vmax),F(1)),rows,off,hg,t["scale"]

def tail(a,s,V,rows,off,scale):
    """Uniform norm error from deleting edges k>=K and reducing the tail."""
    b,c,d,e,f=[max(abs(r[i]) for r in rows) for i in range(1,6)]
    A,B,C,D,E,H,J=map(abs,off)
    def bound(K):
        if (K+1)**2*a>K*K:
            return None
        z=a**K
        y=s*K
        diag=z*(b+y*c+z*(d+y*e+y*y*f))
        edge=(K+1)*z*(A+B+y*(C+D)+z*(E+y*(H+J))) if V else F(0)
        return (diag+edge)/scale
    lo,hi=3,4
    eps=F(1,10**13)
    while True:
        err=bound(hi)
        if err is not None and err<=eps:
            break
        lo,hi=hi,2*hi
        require(hi<=131072,"degree cap")
    while hi>lo+1:
        mid=(hi+lo)//2
        gap=bound(mid)
        if gap is not None and gap<=eps:
            hi=mid
            err=gap
        else:
            lo=mid
    return hi,err

def truncate(a,s,V,rows,off,hg,scale,K):
    """Finite u diagonal, u edge squares, and supremum of scalar columns."""
    diag,squares=[],[]
    solo=F(max(row[0] for row in rows),scale)
    z=F(1)
    for k in range(1,K+1):
        z*=a
        for f in ((1,) if k==1 else (0,1)):
            g=s*(k-1+f)
            b,c,d,e,y,j=rows[2*f+k%2]
            val=(b+z*(c+d*g+z*(e+g*(y+g*j)))+(hg if f==0 and k==3 else 0))/scale
            if f==1:
                solo=max(solo,val)
            else:
                diag.append(val)
        if 2<=k<K:
            te,to=(z*a,z) if k%2 else (z,z*a)
            je=s*(k-1+k%2)*te
            jo=s*(k-k%2)*to
            edge=sum(v*h for v,h in zip(off,(te,to,je,jo,te*to,je*to,te*jo)))
            squares.append(edge**2*(k+1)*V/(4*scale**2))
    require(len(squares)+1==len(diag)==K-1,"degrees")
    return diag,squares,solo

def schur(diag,sq,x,lower_pivots):
    p=x-diag[0]
    for b,c in zip(diag[1:],sq):
        if p<=0:
            return False
        p=x-b+((-c)//p if lower_pivots else -(c//p))
    return p>0

def interval(diag,sq,solo):
    dl=[v*S//1 for v in diag]
    du=[ceil(v*S) for v in diag]
    ql=[v*S**2//1 for v in sq]
    qu=[ceil(v*S**2) for v in sq]
    lo=max(max(dl),solo*S//1)
    high=max(max(du)+2*(isqrt(max(qu))+1)+1,ceil(solo*S)+1)
    require(schur(du,qu,high,True),"initial upper bracket")
    while high-lo>10**11:
        mid=(lo+high)//2
        if mid<=solo*S:
            lo=mid
        elif schur(du,qu,mid,True):
            high=mid
        elif not schur(dl,ql,mid,False):
            lo=mid
        else:
            break
    return F(lo,S),F(high,S)

def bounds(path,Vmax=None,info=None):
    """Upper and lower enclosure for the relaxed spectral problem at Vmax."""
    t=load(path)
    a,s,V,rows,off,hg,scale=parameters(t,Vmax)
    K,err=tail(a,s,V,rows,off,scale)
    diag,sq,solo=truncate(a,s,V,rows,off,hg,scale,K)
    l,h=interval(diag,sq,solo)
    if info is not None:
        info.update(K=K,residual=err,V=V)
    # The truncated operator contains the exact finite block and the four
    # limiting diagonal entries, giving a lower bound for the supremum.
    return l,h+err

def upper(path,Vmax=None):
    return F(ceil(bounds(path,Vmax)[1]*10**12),10**12)

if __name__=="__main__":
    import sys
    inputs=list(map(Path,sys.argv[1:])) or sorted((Path(__file__).resolve().parent.parent/'flipplus').glob("[0-9]*_*.json"))
    require(inputs,"no input")
    for file in inputs:
        info={}
        l,h=bounds(file,info=info)
        print(file.name,"V",info["V"],"K",info["K"],"lower floor",l*10**12//1,
              "upper ceil",ceil(h*10**12),"ticks 1e-12",flush=True)
