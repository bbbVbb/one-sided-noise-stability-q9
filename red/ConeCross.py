"""Compare exact cone8 finite controls to direct scalar substitutions.
No floating decisions. Includes interpolation and the extra spatial row ordering.
"""
from fractions import Fraction as Q
from pathlib import Path
from math import comb
from hashlib import sha256
import json,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from red import cone8 as spec
from lead import ConeSpace as space

def need(x,*v):
    if not x:raise ArithmeticError(*v)
def weights(x,n):
    return [comb(n,j)*x**j*(1-x)**(n-j) for j in range(n+1)]
def direct(t,x,allctrl):
    dim=t['dim']
    W,wl,m,ml=(Q(t[k],10000) for k in ('wh','wl','mh','ml'))
    a=(t['lo']*(1-x)+t['hi']*x)/10000
    p=[((1-x)*u+x*v)/10**9 for u,v in zip(t['left'],t['right'])]
    n=62+len(t['cuts'])
    b=(wl+W)/2
    V=3*wl-2*m*m
    r=a*a
    s=1-r
    def coeff(j):
        ev=j+j%2
        odd=2*j+1-ev
        t,u=a**ev,a**odd
        v,w=(ev-1)*s*t,(odd-1)*s*u
        return t,u,v,w,t*u,v*u,t*w
    def adj(j):
        if j<=1:return Q(0)
        return sum(c*y for c,y in zip(coeff(j),p[46:53]))
    # Reconstruct appended spatial columns and H1 using the actual port.
    L,H,u,v,W_,wl_,mh,cuts,ticks=space.prepare(t)
    denom,pc,pen=space.time_controls(L,H,u,v,W_,wl_,mh,cuts,ticks)
    ctrl=weights(x,8)
    def col(j):return sum(row[j]*y for row,y in zip(pc,ctrl))/denom
    need([col(j) for j in range(-17,-1)]==p[53:62]+p[46:53],'columns')
    need(col(-1)==sum(z*y for z,y in zip(p[46:53],coeff(1))),'H1')
    for i,c in enumerate(cuts):need(col(48+2*i)==p[62+i]/(1-abs(c))**2,'cut')
    chi=p[n+1]
    W0=p[54]+a*p[56]+r*p[58]+p[59]+p[60]
    def aux(j):return p[n+2+5*(j-1):n+2+5*j]
    for d in range(1,dim+1):
        e=1-d%2
        k=d-1
        I=int(d==1)
        T=a**d
        J=s*k*T
        y=[0]*46
        y[0]=1
        y[4:14]=[e*T*T,(1-e)*T*T,e*T,(1-e)*T,e,e*T*J,(1-e)*T*J,e*J,(1-e)*J,1-T*T-s*d*r**k]
        y[15:18]=[I,I,I*a]
        y[20:22]=[e*J*J,(1-e)*J*J]
        y[24]=-a*I
        y[25]=W-I
        y[29]=I-wl
        y[30]=Q('.75')-I-Q('.43')*e+max(Q(0),m-Q('.5'))*spec.expupper(-Q('4.9')*(wl-m*m))
        y[32]=a*s*((1+a)**8-(1-a)**8)/2
        y[35]=3*(wl+W)*I-3*wl*W-2*ml**4
        y[36]=-a*s*I
        y[37]=-3*s*r*r*b*(2*I-b)
        for i,q in enumerate(ticks,38):
            y[i]=int(d==3)+q*q*(b*b*(6*b-9*V)+18*b*(b-V)*(I-b)+max(0,18*W-9*V)*((W-wl)/2)**2)
        diagonal=sum(v*z for v,z in zip(y,p))+(2*b*I-b*b)*W0
        vals=allctrl[d]
        ws=weights(x,len(vals)-1)
        c=[sum(w*Q(v[j],de) for w,(de,v) in zip(ws,vals)) for j in range(6)]
        for G,A,B in [(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1)]:
            P=A*d*W if d>=2 else Q(0)
            R=B*(d+1)*W
            M=P+R
            H=a**(d-1)*(P+r*R)
            val=diagonal*G*G+p[53+e]*M*M+p[55+e]*M*H+p[57+e]*H*H
            if d==2:val+=p[59]*P*P+p[60]*P*M+p[61]*G*P
            if d%2:val+=chi*G*M
            if d<dim:val+=aux(d)[0]*G*R
            if d>=2:val-=aux(d-1)[0]*G*P
            val+=adj(d)*G*R*(Q(1,2) if d<dim else Q(1))+adj(d-1)*G*P/2
            if d<dim:val+=aux(d)[1]*G*G
            if d>1:val+=aux(d)[2]*G*G-aux(d-1)[1]*P*P/(d*W)
            val-=(aux(d+1)[2] if d<dim else aux(dim)[1])*R*R/((d+1)*W)
            for h in range(2,dim):
                norm=(P*P if d==h+1 else 0)-(R*R if d==h-1 else 0)
                mass=G*G if d==h else 0
                val+=aux(h)[3]*(W*mass-norm)+aux(h)[4]*(norm-(wl-2*min(h*m*m,W))*mass)
            want=sum(z*q for z,q in zip(c,(G*G,G*A,G*B,A*A,A*B,B*B)))
            need(val==want,d,x,G,A,B,val-want)
def check(t):
    vals={d:[] for d in range(1,t['dim']+1)}
    spec.finite(t,spec.validate(t),lambda d,scale,row:vals[d].append((scale,row)))
    for x in ([Q(0)] if t['lo']==t['hi'] else [Q(0),Q(1,3),Q(1)]):
        direct(t,x,vals)
    return spec.compute(t)

if __name__=='__main__':
    tables={}
    for f in sorted((ROOT/'lead'/'cexact').glob('*.json')):
        b=f.read_bytes()
        t=json.loads(b)
        tables[t['lo'],t['mh'],t['wh'],t['wl']]=t
        v=check(t)
        print(f.name,sha256(b).hexdigest()[:16],'U',v[0],'K',v[4],flush=True)
    for l,h in [(6100,6800),(7600,8400)]:
        a,b=[tables[x,1540,6410,6390] for x in (l,h)]
        need(a['dim']==b['dim'] and a['cuts']==b['cuts'])
        t=dict(a,hi=h,right=b['right'])
        print('synthetic interval',l,h,check(t)[0],flush=True)
    print('PASS finite and spatial-column identities',len(tables))
