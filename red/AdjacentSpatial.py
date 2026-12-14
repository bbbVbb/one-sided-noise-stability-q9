"""Independent adjacent-row port using the original unmodified center/Spatial.py.
Reuses base cuts, budgets, cap bounds, monomial controls and Sturm test only.
Extra time controls by interpolation. Aggregate each spatial side before rounding.
"""
from pathlib import Path
from fractions import Fraction as Q
from hashlib import sha256
from math import lcm
from functools import lru_cache
import sys,json
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from center import Spatial as base
from HighCheck import controls
S=10**15
def need(test,*arg):
    if not test:raise ArithmeticError(*arg)
def ceil(x,d):return -((-x)//d)

def setup(t,offset,count):
    L,R=t['left'],t['right']
    ticks=[Q(x,1000) for x in t.get('ticks',[200,400,600,850,1000,1250,1500,2000])]
    j=38+len(ticks)
    compressed=dict(t)
    for side in ('left','right'):
        p=t[side]
        need(all(type(x) is int for x in p) and min(p[38:j])>=0)
        compressed[side]=p[:38]+[0,0]+p[j+7:]
    l,h,left,right,W,w,m,cuts=base.prepare(compressed)
    # Restrict rationally to a subwindow retaining the original affine multipliers.
    def restrict(x,y):
        return x+(y-x)*Q(offset,count),x+(y-x)*Q(offset+1,count)
    l,h=restrict(l,h)
    left,right=map(list,zip(*(restrict(x,y) for x,y in zip(left,right))))
    d,pc,zc=base.time_controls(l,h,left,right,W,w,m,cuts)
    # Extra components at 9 nodes recover exact time controls.
    U=3*w-2*m*m
    v=[]
    for i in range(9):
        a=l+(h-l)*i/8
        p=[Q((8*count-8*offset-i)*x+(8*offset+i)*y,8*count*10**9) for x,y in zip(L,R)]
        A=sum((2*r-3*r*r*U)*p[k] for k,r in enumerate(ticks,38))
        B=-sum(2*r*p[k] for k,r in enumerate(ticks,38))
        q=p[j:j+7]
        T1,T2=a,a*a
        J1,J2=Q(0),(1-a*a)*a*a
        h1=sum(x*y for x,y in zip(q,(T2,T1,J2,J1,T2*T1,J2*T1,T2*J1)))
        v.append([A,B,*q,h1])
    cols=[controls(s) for s in zip(*v)]
    need(all((z*d).denominator==1 for col in cols for z in col))
    ex=[[int(z*d) for z in row] for row in zip(*cols)]
    return l,h,cuts,d,pc,zc,ex

def verify(t,threshold,offset,count):
    a,b,cuts,d,pc,zc,ex=setup(t,offset,count)
    cap=base.cap_source(a,b)
    # Include every supplied cut location, even if both weights vanish.
    knots=sorted({-1000,0,1000,*t['cuts']})
    layers=[(u,v,1000,i) for i,(u,v) in enumerate(zip(knots,knots[1:]))]
    raw=[base.poly(cuts,Q(l+h,2000),d,pc,zc) for l,h,_,_ in layers]
    common=[]
    for p,(A,B,*q) in zip(pc,ex):
        pe,po=S*p[20]//d-1,S*p[21]//d-1
        K=4*pe*po
        e2=S*p[33]//d
        quart=K*(S*(p[41]+A)//d-100)-po*e2**2
        need(min(pe,po,quart)>0)
        common.append((pe,po,K,e2,quart))
    @lru_cache(512)
    def side(seg,e,sign):
        l,h,z,key=seg
        f,V=base.powers(l,h,z,9,9)
        o=1-e*e
        lead=int(sign>0)
        out=[]
        for p,(A,B,q1,q2,q3,q4,q5,q6,q7,G),(C,J) in zip(pc,ex,raw[key][0]):
            # Each ordinary or j-linear coefficient formed exactly at scale 4*d*f,
            # then floored once per side. Common terms placed on the positive side.
            block=[]
            for powers in V:
                x=powers[1]
                xx=powers[2]
                s0=4*lead*f
                cost=sum(v*y for v,y in zip(powers,C))
                j=sum(v*y for v,y in zip(powers,J))
                terms=[
                    s0*(p[42]+B)*o+2*sign*p[34]*x,
                    s0*(p[15]+p[30]*e*e-(p[43]+G)*e)+2*(p[19]-p[44])*x,
                    s0*p[16]*o+2*(sign*p[17]+o*q1+sign*e*q2)*x+sign*(p[24]+q5)*xx,
                    s0*(p[40]+p[0]+p[2]*e+p[8]*e*e)+4*cost+2*(e*p[6]+sign*o*p[7])*x,
                    s0*(p[3]+p[11]*e)+4*j+2*p[9]*x,
                    s0*p[12]*o+sign*(4*j+2*p[10]*x),
                    s0*q3*o+2*sign*(q6-p[36])*x,
                    s0*(p[18]+q4*e)+2*(q7+p[36])*x]
                block.append(tuple(S*v//(4*d*f) for v in terms))
            out.append(block)
        return out
    @lru_cache(512)
    def choices(seg):return base.make_budget(cap(seg),raw[seg[3]][1],seg,d)
    @lru_cache(10000)
    def charge(seg,l,q):return base.budget(choices(seg),(l,q))
    coupled=any(p[36] for p in pc)
    def costs(seg,t):
        if not coupled:
            u=charge(seg,0,1)
            return u,u
        return charge(seg,t[0],t[2]),charge(seg,t[1],t[2])
    threshold_cost=ceil(threshold.numerator*S,threshold.denominator)+100
    need(S%base.S==0)
    scale=S//base.S
    def test(x,y,e):
        U,V=side(x,e,1),side(y,e,-1)
        X0,X1=costs(x,y)
        Y0,Y1=costs(y,x)
        den=162*d*x[2]*y[2]
        for k in range(9):
            pe,po,K,r,A=common[k]
            cross=S*(pc[k][4]-pc[k][5])
            for i,(b0,c0,d0,f0,h0,j0,u0,v0) in enumerate(U[k]):
                z=cross*((9-i)*x[0]+i*x[1])
                for l,(b1,c1,d1,f1,h1,j1,u1,v1) in enumerate(V[k]):
                    h,j,u,v=h0+h1,j0+j1,u0+u1,v0+v1
                    loss=ceil(scale*((9-l)*X0[k][i]+l*X1[k][i]+(9-i)*Y0[k][l]+i*Y1[k][l]),18)
                    val=f0+f1+z*((9-l)*y[0]+l*y[1])//den-loss-threshold_cost
                    E=K*val-po*h*h-pe*j*j
                    B=K*(b0+b1)-2*po*r*u
                    C=K*(c0+c1)-po*(u*u+2*r*h)-pe*v*v
                    D=K*(d0+d1)-2*po*h*u-2*pe*j*v
                    if not base.quartic(A,B,C,D,E):return False
        return True
    def visit(x,y,e,depth=0):
        if test(x,y,e):return 1
        need(depth<22,'unresolved',x,y,e)
        def halves(seg):
            l,r,z,i=seg
            return (2*l,l+r,2*z,i),(l+r,2*r,2*z,i)
        if (x[1]-x[0])*y[2]>=(y[1]-y[0])*x[2]:
            return sum(visit(s,y,e,depth+1) for s in halves(x))
        return sum(visit(x,s,e,depth+1) for s in halves(y))
    try:
        return sum(visit(x,y,e) for e in [-1,0,1] for i,x in enumerate(layers)
                   for y in (layers if e==0 else layers[:i+1]))
    finally:
        choices.cache_clear()
        side.cache_clear()
        charge.cache_clear()

if __name__=='__main__':
    strip=int(sys.argv[1]) if len(sys.argv)>1 else 4400
    folder=ROOT/'high'/'joint'
    manifest=json.loads((folder/('manifest%d.json'%strip)).read_bytes())
    from spectrum.adjacent import upper
    count=0
    edge=manifest['range'][0]
    for row in manifest['tables']:
        z=(folder/('tables%d'%strip)/row['file']).read_bytes()
        need(sha256(z).hexdigest()==row['sha256'])
        t=json.loads(z)
        need(t['lo']==edge<t['hi'] and t['mh']==6000 and t['ml']==0 and t['wh']==strip)
        need(t['wl']==(0 if strip==4400 else 4400))
        edge=t['hi']
        thr=Q(row['threshold'])
        need(upper(t)==Q(row['upper'])==thr-Q(1,1000))
        parts=1 if t['lo']<9100 else 2
        n=sum(verify(t,thr,o,parts) for o in range(parts))
        count+=n
        print('PASS',row['file'],n,flush=True)
    need(edge==manifest['range'][1])
    print('PASS adjacent spatial',strip,'leaves',count)

