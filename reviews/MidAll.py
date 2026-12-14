"""Whole-table extension of the reviewer script in high/gram/MidReview.md."""
import sys,os
from pathlib import Path
if not __debug__:raise RuntimeError("enable assertions")
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))

import verify as v
from spectrum import powerD as D, powerE as E
from center import powerC as C
from fractions import Fraction as F
from math import factorial, isqrt, comb
from collections import Counter
from hashlib import sha256

def rm74(t):
    return dict(t,**{j:t[j][:74]+t[j][75:] for j in ('left','right')})
def ceilq(x,k=24):
    return F(-((-x*10**k)//1),10**k)
def root(x):
    u=F(isqrt((x*10**36)//1),10**18)
    assert u*u<=x<(u+F(1,10**18))**2
    return u+F(1,10**18)
def expm(x):
    return ceilq(1/sum(x**j/factorial(j) for j in range(57)))
c=F('.797885')
def coeff(L,H,b,e):
    q=(L+H)/2
    x=b*root(1/L)
    p=F('3.14159265358979')
    T=F(1,4)+x*x/8+F('.798')*(x*expm(1/(2*x*x))+F('.858')*(2*expm(p*p/(16*x*x))/p**2+F('1.773')*x*(F('.08')+F('.18')*x*x)))
    def price(w):
        return c*(root(1/q)*(w+q)/2+T*b*b*root(1/(w if e else L)))
    slope=(price(H)-price(L))/(H-L)
    return [ceilq(price(L)+(i-L)*slope) for i in (0,1)]
signs=[(1,0,0),(0,1,0),(0,0,1),(0,1,1),(1,0,1),(1,1,0)]
def check(nm):
    e=nm[0]=='E'
    spec=E if e else D
    t=v.read(v.top/'middle'/nm)
    L,W,b=(F(t[k],10000) for k in ('wl','wh','mh'))
    m=(W+L)/2
    U=3*L-2*b*b
    A=coeff(L,W,b,e)
    Dm=t['dim']
    n=74+e+len(t['cuts'])
    def j(d):return n+2+5*(d-1)
    rec=[[] for d in range(Dm+1)]
    def save(d,scale,u):
        assert all(type(x) is int for x in u)
        rec[d].append((scale,u))
    finite,tan,lim=spec.finite(t,n,save)
    tail,K,eta,rho=spec.tail(t,n,lim)
    upper=ceilq(finite+tan+tail,12)
    assert upper==spec.upper(t)
    print(nm,Dm,K,upper,eta,rho)
    lam=finite/(3-L)
    N=len(rec[1])-1
    assert N==2*Dm+5
    for d in range(1,Dm+1):
        for den,(gg,gp,gr,pp,pr,rr) in rec[d]:
            x=lam*den-gg
            y=d*W*lam*den-pp
            z=(d+1)*W*lam*den-rr
            assert min(x,y,z)>=0 and min(4*x*y-gp*gp,4*y*z-pr*pr,4*x*z-gr*gr)>=0
            assert 4*x*y*z>=gp*gr*pr+x*pr*pr+y*gr*gr+z*gp*gp
    for tau in (F(0),F(1,3),F(1)):
        a=(t['lo']*(1-tau)+tau*t['hi'])/10000
        r=a*a
        s=1-r
        p=[(l*(1-tau)+u*tau)/10**9 for l,u in zip(t['left'],t['right'])]
        wt=[comb(N,k)*tau**k*(1-tau)**(N-k) for k in range(N+1)]
        zero=p[54]+a*p[56]+r*p[58]+p[59]+p[60]
        assert tan>=zero*(W-L)**2/4
        def diag(d,stop=False):
            q=int(d%2==0)
            i=int(d==1)
            T=0 if stop else a**d
            J=s*(d-1)*T
            z=p[0]+p[8]*q+p[13]*(1-T*T-s*d*T*T/r)
            z+=p[5-q]*T*T+p[7-q]*T+p[10-q]*J*T+p[12-q]*J+p[21-q]*J*J
            z+=i*(p[15]+p[16]+a*p[17]-a*p[24]-s*a*p[36])
            z+=p[23]*A[i]+p[25]*(W-i)+p[29]*(i-L)+p[30]*(F('.75')-i-F('.43')*q)
            z+=p[32]*a*s*((1+a)**8-(1-a)**8)/2
            z+=p[35]*(3*((W+L)*i-L*W)-2*b*b*i)+(zero-3*p[37]*s*r*r)*m*(2*i-m)
            cubic=m*m*(6*m-9*U)+18*m*(m-U)*(i-m)+max(0,18*W-9*U)*(W-L)**2/4
            for k,x in enumerate([200,400,600,850,1000,1250,1500,2000],38):
                z+=p[k]*((d==3)+cubic*F(x,1000)**2)
            for k,x in enumerate([1,1,3,3,8,8,24,24],66):
                z+=p[k]*r*s*(F(2,x)*(d==2)+F(x,4)*(W*(3*(W-L)+4*b*b))**2)
            if e:z+=p[74]*(F('.677')-i-F('.2')*q)
            if d==Dm+1:z+=p[j(Dm)+1]
            return z
        def edge(d):
            if d<=1:return 0
            even,odd=sorted([d,d+1],key=lambda x:x%2)
            E1,O1=a**even,a**odd
            E2,O2=s*(even-1)*E1,s*(odd-1)*O1
            return sum(i*h for i,h in zip(p[46:53],(E1,O1,E2,O2,E1*O1,E2*O1,E1*O2)))
        def val(d,g,u,v):
            P=d*W*u*(d!=1)
            R=(d+1)*W*v
            y=diag(d)*g*g
            q=int(d%2==0)
            M=P+R
            H=P*a**(d-1)+R*a**(d+1)
            J=s*((d-2)*P*a**(d-1)+d*R*a**(d+1))
            y+=p[53+q]*M*M+p[55+q]*M*H+p[57+q]*H*H+p[62+q]*M*J+p[64+q]*H*J
            y+=p[n+1]*(1-q)*g*M
            y+=g*(edge(d-1)*P/2+edge(d)*R/(1 if d==Dm else 2))
            if d==2:y+=p[59]*P*P+p[60]*M*P+p[61]*g*P
            if d<Dm:y+=p[j(d)]*g*R+p[j(d)+1]*g*g
            if d>1:y+=-p[j(d-1)]*g*P+p[j(d)+2]*g*g-p[j(d-1)+1]*P*P/(d*W)
            y-=(p[j(d+1)+2] if d<Dm else p[j(Dm)+1])*R*R/((d+1)*W)
            for k in range(max(2,d-1),min(Dm,d+2)):
                H0=(g*g if d==k else F(0))
                J0=(P*P if k==d-1 else -R*R if k==d+1 else F(0))
                y+=p[j(k)+3]*(W*H0-J0)+p[j(k)+4]*(J0-(L-2*min(k*b*b,W))*H0)
            return y
        for d in range(1,Dm+1):
            q=[sum(z*F(U[i],den) for z,(den,U) in zip(wt,rec[d]) if z) for i in range(6)]
            for g,u,vv in signs:
                z=sum(x*y for x,y in zip(q,(g*g,g*u,g*vv,u*u,u*vv,vv*vv)))
                assert z==val(d,g,u,vv),(d,tau,z-val(d,g,u,vv))

        maxp=F(max(map(abs,t['left']+t['right'])),10**9)
        hi=F(t['hi'],10000)
        assert (K+2)**2*hi<=(K+1)**2 and 40*maxp*(K+2)**2*hi**K<=F(1,10**10)
        pivot=None
        spill=square=F(0)
        for d in range(Dm+1,K+3):
            q=int(d%2==0)
            B=p[n+1]*(1-q)
            def joint(M,R):
                h1,h2=(F(0),F(0)) if d>K else (a**(d-1)*(M-R),a**(d+1)*R)
                H=h1+h2
                J=s*((d-2)*h1+d*h2)
                return p[53+q]*M*M+p[55+q]*M*H+p[57+q]*H*H+p[62+q]*M*J+p[64+q]*H*J
            cc=joint(1,0)
            rr=joint(0,1)
            cr=joint(1,1)-cc-rr
            u=eta-cc
            assert u>0
            dd=diag(d,d>K)+spill+B*B/(4*u)
            pivot=-ceilq(-(rho-dd-(square/pivot if pivot is not None else 0)),32)
            assert pivot>0 or (d==K+2 and pivot==0)
            co=(edge(d) if d<=K else F(0))+B*cr/(2*u)
            square=co*co*(d+1)*W/4
            spill=max(0,rr+cr*cr/(4*u))*(d+1)*W
        assert spill==square==0
    print('PASS',nm,Dm,K,N,sum(len(r) for r in rec),flush=True)
    return sum(len(r) for r in rec)

if __name__=='__main__':
    import multiprocessing as mp
    files=v.specs('middle')
    names=[f.name for f,mode in files]
    assert len(set(names))==130
    with mp.Pool(int(sys.argv[1]) if len(sys.argv)>1 else 4) as pool:
        checks=pool.map(check,names,chunksize=1)
    print('PASS 130 tables',sum(checks),'controls')

