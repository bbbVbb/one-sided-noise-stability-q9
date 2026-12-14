"""Exact cross-check of powerE finite forms and tail shift, adapted from red/ConeCross.py.
Uses direct scalar substitutions and a separate Schur test at rational parameters.
The checks at sample parameters are diagnostics, not an interval proof.
"""
from fractions import Fraction as Q
from pathlib import Path
from math import comb
from hashlib import sha256
import json,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from spectrum import powerE as spec
from spectrum import powerE_local as local
from lead.ecbuild import convert
from math import factorial

def need(x,*v):
    if not x:raise ArithmeticError(*v)
def weights(x,n):
    return [comb(n,j)*x**j*(1-x)**(n-j) for j in range(n+1)]
def independent23(l,W,m):
    def root(v):
        # First integer n with v*n^2 > 10^36.
        a,b=0,10**21
        need(v*b*b>10**36)
        while a+1<b:
            j=(a+b)//2
            if v*j*j>10**36:b=j
            else:a=j
        return Q(b,10**18)
    def ceil(v):return Q(-((-v*10**24)//1),10**24)
    def expminus(t):return ceil(1/sum(t**k/factorial(k) for k in range(57)))
    mid=(l+W)/2
    base=root(mid)
    if not l:return tuple(ceil((i+mid)*base/2) for i in (1,0))
    slope=intercept=Q(0)
    if m:
        L,R=root(l),root(W)
        z=m*L
        pi=Q('3.14159265358979')
        T=(Q(1,4)+z**2/8+Q('.798')*z*expminus(1/(2*z*z))
            +Q('.798')*Q('.858')*(2*expminus(pi**2/(16*z*z))/pi**2
              +Q('1.773')*z*(Q('.08')+Q('.18')*z**2)))
        slope=(R-L)/(W-l) if W>l else Q(0)
        intercept=L-slope*l
        slope*=T*m*m
        intercept*=T*m*m
        need(slope*l+intercept==T*m*m*L and slope*W+intercept==T*m*m*R)
    out=tuple(ceil(Q('.797885')*((i+mid)*base/2+slope*i+intercept)) for i in (1,0))
    for w in (l,W):
        need(w*out[0]+(1-w)*out[1]>=Q('.797885')*((w+mid)*base/2+slope*w+intercept))
    return out
def direct(t,x,allctrl,result):
    dim=t['dim']
    W,wl,m,ml=(Q(t[k],10000) for k in ('wh','wl','mh','ml'))
    a=(t['lo']*(1-x)+t['hi']*x)/10000
    p=[((1-x)*u+x*v)/10**9 for u,v in zip(t['left'],t['right'])]
    n=75+len(t['cuts'])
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
    ticks=[Q(q,1000) for q in (200,400,600,850,1000,1250,1500,2000)]
    VT=[Q(q,4) for q in (-1,1,-3,3,-8,8,-24,24)]
    first=independent23(wl,W,m)
    need(first==spec.firstlevel(wl,W,m),'firstlevel')
    budget2=2*W**2*(3*(W-wl)+4*m*m)**2
    _,finite,tangent,tail,K,eta,rho=result
    piv=None
    next_diag=Q(0)
    edge2=Q(0)
    def independent35(side):
        val=side[35]
        pos=max(val,0)
        upper,lower=pos+1,0
        if wl:
            while upper>lower+1:
                h=(upper+lower)//2
                if 256*W**5*h*h <= Q('.797885')**2*side[23]**2*(2*W+m*m)**2:lower=h
                else:upper=h
        sig=min(0,val)
        need(spec.split35(side,wl,W,m)[-2:]==[lower,sig],'split35')
        return lower,sig,pos-lower
    beta,nu,excess=[((1-x)*u+x*v)/10**9 for u,v in zip(independent35(t['left']),independent35(t['right']))]
    need(beta+nu+excess==p[35] and min(beta,excess,-nu)>=0)
    need(256*W**5*beta**2<=Q('.797885')**2*p[23]**2*(2*W+m*m)**2)
    chi=p[n+1]
    W0=p[54]+a*p[56]+r*p[58]+p[59]+p[60]
    def aux(j):return p[n+2+5*(j-1):n+2+5*j]
    for d in range(1,K+3):
        e=1-d%2
        k=d-1
        I=int(d==1)
        T=a**d if d<=K else Q(0)
        J=s*k*T
        y=[0]*46
        y[0]=1
        y[4:14]=[e*T*T,(1-e)*T*T,e*T,(1-e)*T,e,e*T*J,(1-e)*T*J,e*J,(1-e)*J,1-T*T-(s*d*r**k if d<=K else 0)]
        y[15:18]=[I,I,I*a]
        y[20:22]=[e*J*J,(1-e)*J*J]
        y[23]=first[0 if d==1 else 1]
        y[24]=-a*I
        y[25]=W-I
        y[29]=I-wl
        y[30]=Q('.75')-I-Q('.43')*e+max(Q(0),m-Q('.5'))*spec.expupper(-Q('4.9')*(wl-m*m))
        y[32]=a*s*((1+a)**8-(1-a)**8)/2
        sec=(wl+W)*I-wl*W
        tan=2*b*I-b*b
        diag35=excess*(3*sec-2*ml**4)+beta*(3*sec-2*m*m*I)+nu*(3*tan-2*m*m*I)
        y[36]=-a*s*I
        y[37]=-3*s*r*r*b*(2*I-b)
        for i,q in enumerate(ticks,38):
            y[i]=int(d==3)+q*q*(b*b*(6*b-9*V)+18*b*(b-V)*(I-b)+max(0,18*W-9*V)*((W-wl)/2)**2)
        diagonal=diag35+sum(v*z for v,z in zip(y,p))+(2*b*I-b*b)*W0
        diagonal+=sum(p[j]*r*s*(int(d==2)+q*q*budget2)/(2*abs(q)) for j,q in enumerate(VT,66))
        diagonal+=p[74]*(Q('.677')-int(d==1)-Q(1,5)*int(d%2==0))
        if d>dim:
            # Rebuild M^2, MR and R^2 by evaluations in physical variables.
            def quadratic(M,R):
                P=M-R
                H=a**(d-1)*P+a**(d+1)*R if d<=K else Q(0)
                JH=s*((d-2)*a**(d-1)*P+d*a**(d+1)*R) if d<=K else Q(0)
                return p[53+e]*M*M+p[55+e]*M*H+p[57+e]*H*H+p[62+e]*M*JH+p[64+e]*H*JH
            mm=quadratic(1,0)
            rr=quadratic(0,1)
            mr=quadratic(1,1)-mm-rr
            gamma=chi*(d%2)
            if d==dim+1:diagonal+=aux(dim)[1]
            need(eta>mm,'tail M',d)
            aa=diagonal+next_diag+gamma**2/(4*(eta-mm))
            next_diag=(d+1)*W*max(Q(0),rr+mr**2/(4*(eta-mm)))
            cur=rho-aa
            if edge2:
                need(piv>0,'zero pivot',d)
                cur-=edge2/piv
            piv=Q((cur*10**32)//1,10**32)
            need(piv>=0,'negative pivot',d,cur)
            edge2=((adj(d) if d<=K else Q(0))+gamma*mr/(2*(eta-mm)))**2*(d+1)*W/4
            continue
        vals=allctrl[d]
        ws=weights(x,len(vals)-1)
        c=[sum(w*Q(v[j],de) for w,(de,v) in zip(ws,vals)) for j in range(6)]
        for G,A,B in [(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1)]:
            P=A*d*W if d>=2 else Q(0)
            R=B*(d+1)*W
            M=P+R
            H=a**(d-1)*(P+r*R)
            val=diagonal*G*G+p[53+e]*M*M+p[55+e]*M*H+p[57+e]*H*H
            JH=s*((d-2)*a**(d-1)*P+d*a**(d+1)*R)
            val+=p[62+e]*M*JH+p[64+e]*H*JH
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
    need(max(Q(0),W0)*((W-wl)/2)**2<=tangent,'zero')
    wstar=max(wl,min(W,Q(1,2)))
    need(tail>=rho*(1-wl)+eta*wstar*(1-wstar)+Q(1,10**10),'tail')
    need(result[0]>=tail+tangent+finite,'total')
def check(t):
    vals={d:[] for d in range(1,t['dim']+1)}
    width=spec.validate(t)
    fee,_,_=spec.finite(t,width,lambda d,scale,row:vals[d].append((scale,row)))
    result=spec.compute(t)
    need(result[1]==fee)
    # Check every local shift against the original exact (unrounded) control.
    localfees={d:[] for d in vals}
    localfee,_,_=local.finite_local(t,width,lambda d,scale,row,y:localfees[d].append(Q(y,spec.UNIT)))
    # Check all finite Bernstein matrices at their common certified shift.
    W=Q(t['wh'],10000)
    wl=Q(t['wl'],10000)
    common=fee/(3-wl)
    for d,arr in vals.items():
        need(len(arr)==len(localfees[d]))
        for k,(scale,row) in enumerate(arr):
          for shift in (common,localfees[d][k]):
            a,b,c,u,v,w=(Q(i,scale) for i in row)
            A,B,C=shift-a,d*W*shift-u,(d+1)*W*shift-w
            need(min(A,B,C,4*A*B-b*b,4*A*C-c*c,4*B*C-v*v)>=0,'minor',d)
            need(4*A*B*C-b*c*v-A*v*v-B*c*c-C*b*b>=0,'PSD',d)
    worst=Q(0)
    for k in range(len(vals[1])):
        f=[Q(0)]+[localfees[d][k] for d in vals]+[Q(0),Q(0)]
        need(min(f)>=0)
        cost1=sum(f[:3])
        cost2=max(sum(f[i:i+3]) for i in range(1,len(f)-2))
        for mass in (wl,W):
            worst=max(worst,cost1*mass+cost2*(1-mass))
    need(localfee==min(worst,fee),'local fee')
    localresult=local.compute(t)
    need(localresult[0]<=result[0] and localresult[1]==localfee and localresult[2:]==result[2:])
    need(localresult[0]>=sum(localresult[1:4]))
    for x in ([Q(0)] if t['lo']==t['hi'] else [Q(0),Q(1,3),Q(1)]):
        direct(t,x,vals,result)
    return result,localresult[0]
def pad(t,D):
    # Promote a terminal edge with its exact rational half contribution.
    p=list(t['left'])
    z=t['dim']
    if z==D:return p
    need(z<D)
    a=Q(t['lo'],10000)
    i=z+z%2
    j=2*z+1-i
    I,J=a**i,a**j
    A=(i-1)*(1-a*a)*I
    B=(j-1)*(1-a*a)*J
    p[-5]=round(sum(k*factor for k,factor in zip(p[46:53],(I,J,A,B,I*J,A*J,B*I)))/2)
    p[-2:]=[0,0]
    old=len(p)
    p.extend([0]*(5*(D-z)))
    p[old+2],p[old-4]=p[old-4],0
    return p
if __name__=='__main__':
    tables={}
    windows=[]
    folder=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'lead'/'tbE'
    for f in sorted(folder.glob('*.json')):
        b=f.read_bytes()
        t=json.loads(b)
        if 'row' in t:
            t=convert(f)
            fresh=ROOT/'lead'/'ecx'/f.name
            if fresh.exists():need(t==json.loads(fresh.read_bytes()),'integer conversion',f.name)
        tables[t['lo'],t['mh'],t['wh'],t['wl']]=t
        v,u=check(t)
        print(f.name,sha256(b).hexdigest()[:16],'U',v[0],'K',v[4],'local',u,flush=True)
    need(tables,'no input')
    for key,a in sorted(tables.items()):
        if key not in [(a,3000,6770,6500) for a in (6000,6100,6400)]:continue
        for key2,b in sorted(tables.items()):
            if key2[0]<=key[0] or key[1:]!=key2[1:]:continue
            if a['cuts']!=b['cuts']:continue
            D=max(a['dim'],b['dim'])
            left=pad(a,D)
            right=pad(b,D)
            t=dict(a,hi=key2[0],left=left,right=right,dim=D)
            windows.append(t)
            v,u=check(t)
            print('synthetic interval',key,key2[0],v[0],'local',u,flush=True)
            break
    # Full coverage, partial coverage, mixed signs, wl=0 and no leverage.
    for case,(p1,p2,h1,h2,l) in enumerate([(23,25,2,3,6400),(13,11,10,17,6400),
            (40,19,-2,8,6400),(0,0,5,-4,6100),(90,70,8,17,0),(4,7,3,6,6750)]):
        D=4
        a,b=[ [0]*(75+2+5*D) for _ in range(2)]
        for side in (a,b):side[20]=side[21]=10**9
        a[74],b[74]=(1+case)*10**9,(8+case)*10**9
        a[23],b[23],a[35],b[35]=[i*10**9 for i in (p1,p2,h1,h2)]
        t=dict(lo=6300,hi=6400,ml=2000,mh=3000,wl=l,wh=6750,
               dim=D,cuts=[],left=a,right=b)
        v,u=check(t)
        print('synthetic split',case,v[0],'local',u,flush=True)
    for invalid in (dict(t,mh=3001),dict(t,left=t['left'][:74]+[-1]+t['left'][75:])):
        try:spec.validate(invalid)
        except ValueError:continue
        raise ArithmeticError('did not reject invalid row 74')
    print('PASS fixed, intervals, splits',len(tables),len(windows),6)

