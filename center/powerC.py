"""Order-nine powerC spatial verifier. Exact arithmetic. See powerC.md.
Pure Python 3.12. See Spatial.md for the polynomial identities and error budget.
"""
import sys,json
from pathlib import Path
from time import perf_counter
from fractions import Fraction as F
from math import isqrt,lcm,comb
from functools import cache,lru_cache
from itertools import pairwise

S=10**13
def need(x,*what):
    if not x: raise ValueError(*what)
def ceildiv(x,y):
    return -((-x)//y)
def floorS(x):
    return (x*S)//1
def upperS(x):
    return -floorS(-x)
def sqrtup(x):
    return F(1+isqrt((x*S*S)//1),S)

@lru_cache(4096)
def logs(t):
    # Enclose log(t) in fixed point. Reduced argument between 1 and 2.
    n,d=t.numerator,t.denominator
    need(n>=d>0)
    k=max(0,n.bit_length()-d.bit_length())
    if d<<k>n:k-=1
    d<<=k
    x,y=n-d,n+d
    need(0<=3*x<=y)
    # Powers through 35 and the geometric upper tail.
    scale=10**21
    l=u=0
    p=x*scale//y
    q=ceildiv(x*scale,y)
    for j in range(1,36,2):
        l+=p//j
        u+=ceildiv(q,j)
        p=p*x*x//(y*y)
        q=ceildiv(q*x*x,y*y)
    v,w=(F(2*l,scale),F(2*u+4*q,scale))
    return (v+k*LN2[0],w+k*LN2[1]) if k else (v,w)
# Initialize with log 2 evaluated at the right endpoint of the reduced range.
LN2=(F(0),F(0))
def logtwo():
    t=F(1,3)
    low=sum(2*t**i/i for i in range(1,36,2))
    return low,low+2*t**37/(37*(1-t*t))
LN2=logtwo()

def bern(n,*linear):
    # Product of linear factors in Bernstein degree n, no truncation.
    need(len(linear)<=n)
    coeff=[F(1)]
    for l,h in linear:
        coeff=[u*l+v*h for u,v in zip(coeff+[F(0)],[F(0)]+coeff)]
    m=n-len(linear)
    return [sum(v*comb(m,i-j) for j,v in enumerate(coeff) if 0<=i-j<=m)/comb(n,i)
            for i in range(n+1)]

def sub(U,V):return [x-y for x,y in zip(U,V)]
def time_controls(a,b,L,R,wh,wl,mh,cuts,ticks):
    t=(a,b)
    kv=tuple(sqrtup(z*z*wh/(1-z*z)) for z in t)
    p=list(zip(L,R))
    def row(i,n=8,k=0,useK=False):
        return bern(n,p[i],*([t]*k),*([kv] if useK else []))
    def srow(i,n=8,k=0,useK=False):
        return sub(row(i,n,k,useK),row(i,n,k+2,useK))
    # The odd monomials cancel, so the ninth-order benchmark has degree eight.
    F9=[sum(v)/2 for v in zip(*[[comb(9,m)*x for x in bern(8,*([t]*m))]
                                  for m in range(0,9,2)])]
    cols=[row(i) for i in range(40)]
    U=3*wl-2*mh**2
    A4=sub(sub(cols[35],srow(34,k=1)),srow(37,k=4))
    A3=[-x for x in row(34,k=3)]
    for i,q in enumerate(ticks,38):
        A4=[u+(2*q-3*q*q*U)*v for u,v in zip(A4,row(i))]
        A3=[u-2*q*v for u,v in zip(A3,row(i))]
    # 40..47: F,A4,A3,r*p19,s*p33,r*p14,s*p37,s*p32.
    cols.extend([F9,A4,A3,row(19,k=2),srow(33),row(14,k=2),srow(37),srow(32)])
    penalty=[row(13,7),row(14,7,2),row(37,7,2),row(24,7,0,True),srow(36,7,0,True)]
    for i,c in enumerate(cuts,74):
        size=(1-abs(c))**2
        cols.extend([[x/size for x in row(i)],[x/size for x in srow(i)]])
        penalty.append([x/size for x in row(i,7,2)])
    # Insert immediately BEFORE the legacy trailing 17 columns to preserve
    # all previous negative offsets. New indices in PC are -24..-18.
    cols.extend(row(i) for i in range(62,66))
    def signed(k):
        return [sum((-1 if i%2==0 else 1)*u for i,u in enumerate(v))
                for v in zip(*(row(i,k=k) for i in range(66,74)))]
    term=3*(wh+wl)-4*mh**2
    V,Vr,Vrr=(signed(k) for k in (0,2,4))
    cols.extend((V,Vrr,[term*(x-y) for x,y in zip(Vr,Vrr)]))
    z=38+len(ticks)
    cols.extend(row(i) for i in range(z+7,z+16))
    cols.extend(row(i) for i in range(z,z+7))
    cols.append([sum(v) for v in zip(row(z,k=2),row(z+1,k=1),srow(z+2,k=2),row(z+4,k=3),srow(z+5,k=3))])
    # Clear denominators, including powers of cut positions.
    d=4*10**6*lcm(*(v.denominator for col in cols+penalty for v in col))
    def convert(ar):
        return [tuple(v.numerator*(d//v.denominator) for v in vec) for vec in zip(*ar)]
    return d,convert(cols),convert(penalty)

@lru_cache(4000)
def powers(l,h,q,n,m):
    # Monomial controls on [l/q,h/q] in degree n, only powers <=m.
    den=lcm(*(comb(n,j) for j in range(m+1)))*q**m
    vals=[]
    for i in range(n+1):
        vals.append(tuple(den//(q**j*comb(n,j))*sum(
            comb(i,k)*comb(n-i,j-k)*h**k*l**(j-k)
            for k in range(max(0,i+j-n),min(j,i)+1)) for j in range(m+1)))
    return den,vals

def poly(cuts,ptr,d,PC,ZC):
    # ptr is the midpoint of a block, boundaries include all active cuts.
    active=[]
    for j,c in enumerate(cuts):
        sg=1 if c>=0 else -1
        if sg*(ptr-c)>0:active.append((j,int(c*1000),sg))
    R=[]
    for p in PC:
        # Univariate part of the term independent of L,j,b. J is the common
        # contribution to both linear j coefficients before odd reflection.
        C=[-comb(9,k)*(d//4) for k in range(10)]
        C[0]+=p[13]//2
        C[1]+=(7*d+p[1])//2+p[45]
        C[2]+=(p[4]+p[5])//4-p[13]//2
        C[3]+=(p[14]-p[45])//2
        C[4]+=p[46]//2
        J=[comb(8,k)*(p[32]//2) for k in range(9)]
        J[2]+=p[14]//2
        J[3]+=p[37]//2
        for k in range(9): C[k+1]+=comb(8,k)*(p[47]//2)
        for j,c,sg in active:
            j0=sg*p[48+2*j]//2000000
            c0=sg*p[49+2*j]//2000000
            for k,v in enumerate((c*c,-2000*c,1000000)):
                J[k]+=v*j0
                C[k+1]+=v*c0
        R.append((C,J))
    Zs=[]
    for z in ZC:
        z0=z[0]
        z1=2*z[1]
        for j,c,sg in active:
            z0-=2*sg*z[5+j]*c//1000
            z1+=2*sg*z[5+j]
        Zs.append((z0,z1,3*z[2],z[3],z[4]))
    return R,Zs

def cap_source(a,b):
    ck=[4*z/((1-z*z)*logs((1+z)/(1-z))[0]) for z in (a,b)]
    @cache
    def caps(seg):
        l,h,q,_=seg
        need(-q<=l<h<=q and l*h>=0)
        u,v=F(abs(l),q),F(abs(h),q)
        X=1-(u+v)/2
        k=logs(2/X)[1]-1
        out=[]
        for m,n in [(u,u),(u,v),(v,v)]:
            T=(m+n)/2
            U=m*n
            x=1-T
            xx=1-2*T+U
            rows=[]
            for z,cg in zip((a,b),ck):
                vals=[1-U,1-U-(1-z)/(1+z)*(z+(z-1)*T-U),cg*(X*x+k*xx)]
                if a>=F(2,5):
                    vals.append(1-U-(z+F(3,4))/(1-z)*((1+z)*T-U-z))
                rows.append([upperS(vv) for vv in vals])
            out.append(rows)
        return tuple(tuple(zip(*arr)) for arr in zip(*out))
    # Return candidates indexed by type, time endpoint, spatial coefficient.
    def run(seg):
        x,y=caps(seg)
        return tuple(zip(x,y))
    return run

# h degree 7, a degree 7, multiplied by cap of degree (2,1).
weights=[[(i+j,comb(7,i)*comb(2,j)) for j in range(3)] for i in range(8)]
def make_budget(candidates,Zs,seg,d):
    l,h,q,_=seg
    f,T=powers(l,h,q,7,2)
    controls=[]
    for k,(z0,z1,z2,g,t) in enumerate(Zs):
        row=[]
        for i,(r,u,v) in enumerate(T):
            Z=ceildiv(S*(r*z0+u*z1+v*z2),d*f)
            n0=ceildiv(S*g*(r+u),d*f)
            n1=ceildiv(S*t,d)
            need(n0>=0 and n1>=0)
            P=[]
            for lo,hi in candidates:
                a0=(7-k)*lo[0]+k*hi[0]
                a1=(7-k)*lo[1]+k*hi[1]
                a2=(7-k)*lo[2]+k*hi[2]
                value=((7-i)**2*a0+2*i*(7-i)*a1+i*i*a2)//343
                P.append((value,lo,hi,max(a0,a1,a2)//224))
            score,lo,hi,small=min(P)
            row.append((Z,n0,n1,4*max(1,score,small),lo,hi))
        controls.append(row)
    return controls

def budget(controls,other):
    # At a fixed other h, upper bound max_{0<=b²<=cap} Z b² + N b.
    l,h=other
    vals=[[0]*10 for _ in range(9)]
    for k,row in enumerate(controls):
        for i,(Z,n0,n1,f,lo,hi) in enumerate(row):
            N=n0+ceildiv(n1*(l+h),h)
            Q=max(-Z,1+isqrt(N*N*S//f))
            mu=Z+Q
            extra=ceildiv(N*N,4*Q)*S
            w=comb(7,k)
            for j,(idx,weight) in enumerate(weights[i]):
                vals[k][idx]+=weight*w*(extra+mu*lo[j])
                vals[k+1][idx]+=weight*w*(extra+mu*hi[j])
    return tuple(tuple(ceildiv(x,S*comb(8,k)*comb(9,i)) for i,x in enumerate(row))
                 for k,row in enumerate(vals))

def whole(A,B,C,D,E):
    # A(x^2+Bx/(2A))² + a quadratic, then exact Sturm at infinity.
    if E<0 or A<=0:return False
    t=4*A*C-B*B
    if t>=0 and t*E>=A*D*D:return True
    U=3*B*B-8*A*C
    V=2*B*C-12*A*D
    W=B*D-16*A*E
    H=4*A*(U*W-V*V)+3*B*U*V-2*C*U*U
    J=3*B*U*W-4*A*V*W-D*U*U
    K=V*H*J-U*J*J-W*H*H
    if not(U and H and K):return False
    # Sign variations at +infinity must equal those at -infinity.
    # For this nondegenerate chain their sum is four.
    return (U<0)+((U>0)!=(H>0))+((H>0)!=(K>0))==2

def ray(A,B,C,D,E):
    # On [0,+inf), discard favorable odd terms in the first quick test.
    if A<=0 or E<0:return False
    t=4*A*C-(B*B if B<0 else 0)
    if t>=0 and (D>=0 or t*E>=A*D*D):return True
    if E==0:return False
    U=3*B*B-8*A*C
    V=2*B*C-12*A*D
    W=B*D-16*A*E
    H=4*A*(U*W-V*V)+3*B*U*V-2*C*U*U
    J=3*B*U*W-4*A*V*W-D*U*U
    K=V*H*J-U*J*J-W*H*H
    if not(U and H and K):return False
    # Sturm variations at zero and positive infinity. Ignore zero entries.
    inf=(U<0)+((U>0)!=(H>0))+((H>0)!=(K>0))
    if D and W and J:
        return inf==(D<0)+((D>0)!=(W>0))+((W>0)!=(J>0))+((J>0)!=(K>0))
    last=True
    cnt=0
    for t in (D,W,J,K):
        if t:
            cnt+=last!=(t>0)
            last=(t>0)
    return cnt==inf

def quartic(A,B,C,D,E,T):
    if not T:return whole(A,B,C,D,E)
    return ray(A,B,C,D+T,E) and ray(A,-B,C,-D+T,E)

class Unresolved(Exception):pass

def attempt(a,b,L,R,wh,wl,mh,cuts,ticks,threshold,depth_limit=26):
    d,PC,ZC=time_controls(a,b,L,R,wh,wl,mh,cuts,ticks)
    # Singleton: the full polynomial and cost depend on just the control
    # k=0 (evaluate the time Bernstein basis at the left endpoint).
    if a==b:
        PC,ZC=PC[:1],ZC[:1]
    order=(0,) if a==b else (0,8,4,2,6,1,7,3,5)
    cap=cap_source(a,b)
    coupled=bool(L[36] or R[36])
    switches=sorted({-1000,0,1000}|{int(c*1000) for j,c in enumerate(cuts,74) if L[j] or R[j]})
    layers=[(l,h,1000,i) for i,(l,h) in enumerate(pairwise(switches))]
    polynomials=[poly(cuts,F(l+h,2000),d,PC,ZC) for l,h,_,_ in layers]
    constants={}
    for k,p in enumerate(PC):
        F0=S*(p[40]+p[0])//d-upperS(threshold)
        for e in (-1,0,1):
            o=1-e*e
            pe=S*p[20]//d-1
            po=S*p[21]//d-1
            need(pe>0 and po>0)
            # Raw errors in all ordinary coefficients are below 12/S per power.
            # The square completion reserves one unit per quadratic coefficient.
            A=S*(p[41]+p[-11]-e*p[-19])//d-800
            B=S*(p[42]+p[-10])*o//d
            C=S*(p[15]+p[30]*e*e-(p[43]+p[-1]+p[-18])*e+p[-17]*e*e+p[-16]*o+p[-9]*e)//d
            D=S*p[16]*o//d
            E=F0+S*(p[2]*e+p[8]*e*e)//d-800
            e0=S*(p[3]+p[11]*e)//d
            o0=S*p[12]*o//d
            e2=S*(p[33]+e*p[-24])//d
            o2=S*o*p[-23]//d
            o1=S*(p[18]+e*p[-5])//d
            K=4*pe*po
            absL=K*(S*p[23]//d)
            constants[k,e]=(pe,po,e0,o0,e2,o1,o2,K,A,B,C,D,E,absL)
    @cache
    def raw(seg):
        l,h,q,key=seg
        f,Y=powers(l,h,q,9,9)
        terms,_=polynomials[key]
        out=[]
        for k,p in enumerate(PC):
            C,J=terms[k]
            row=[]
            den=d*f
            for i,y in enumerate(Y):
                u=y[1]
                val=sum(v*x for v,x in zip(C,y))
                j=sum(v*x for v,x in zip(J,y))
                entries=(p[34]*u//2,(p[19]-p[44])*u//2+(p[-13]+p[-12])*y[2]//4,p[17]*u//2+(p[24]+p[-4])*y[2]//4,
                         val,p[6]*u//2,p[7]*u//2,p[9]*u//2+j,p[10]*u//2+j,
                         (p[-3]-p[36])*u//2,(p[-2]+p[36])*u//2,p[-8]*u//2,p[-7]*u//2,p[-15]*u//2,p[-14]*u//2,
                         p[-20]*u//2,p[-22]*u//2,p[-21]*u//2)
                row.append(tuple(S*x//den for x in entries))
            out.append(row)
        return out
    @cache
    def side(seg,e,sg):
        o=1-e*e
        out=[]
        for row in raw(seg):
            out.append([(sg*B,C+e*cc+sg*o*oc,sg*D+o*r0+sg*e*r1,val+e*ey+sg*o*oz,Je,sg*Jo,sg*U,V,va,ve,sg*vo)
                        for B,C,D,val,ey,oz,Je,Jo,U,V,r0,r1,cc,oc,va,ve,vo in row])
        return out
    @cache
    def choices(seg):
        return make_budget(cap(seg),polynomials[seg[3]][1],seg,d)
    @lru_cache(12000)
    def budget_at(seg,x):
        return budget(choices(seg),x)
    def costs(seg,t):
        if not coupled:
            v=budget_at(seg,(0,1))
            return v,v
        l,h,q,_=t
        x=F(l,q)
        y=F(h,q)
        return (budget_at(seg,(x.numerator,x.denominator)),
                budget_at(seg,(y.numerator,y.denominator)))
    # Opposite endpoint chords for b. Bilinear contribution uses unrounded h.
    def test(seg,t,e):
        s1=side(seg,e,1)
        s2=side(t,e,-1)
        X,Y=costs(seg,t)
        Z,T=costs(t,seg)
        l,h,q,_=seg
        v,w,r,_=t
        uvden=162*d*q*r
        for k in order:
            p=PC[k]
            pe,po,e0,o0,e20,o1,o20,K,A0,B0,C0,D0,E0,absL=constants[k,e]
            right=s2[k]
            pair=S*(p[4]-p[5])
            for i,(bu,cu,du,fu,ju,ou,lu,mu,au,eu,tu) in enumerate(s1[k]):
                uv=pair*((9-i)*l+i*h)
                cost0=9*X[k][i]
                delta=Y[k][i]-X[k][i]
                E1=E0+fu
                for j,(bv,cv,dv,fv,jv,ov,lv,mv,av,ev,tv) in enumerate(right):
                    je=e0+ju+jv
                    jo=o0+ou+ov
                    extra=ceildiv(cost0+j*delta+(9-i)*Z[k][j]+i*T[k][j],18)
                    f=E1+fv+uv*((9-j)*v+j*w)//uvden-extra
                    E=K*f-po*je*je-pe*jo*jo
                    if E<0:return k,i,j,'constant',E
                    le=lu+lv+S*p[-6]*(1-e*e)//d
                    lo=o1+mu+mv
                    e2=e20+eu+ev
                    o2=o20+tu+tv
                    A=K*(A0+au+av)-po*e2*e2-pe*o2*o2
                    B=K*(B0+bu+bv)-2*(po*le*e2+pe*lo*o2)
                    C=K*(C0+cu+cv+S*(p[-13]-p[-12])*((9-i)*l+i*h)*((9-j)*v+j*w)//uvden)-po*(le*le+2*je*e2)-pe*(lo*lo+2*jo*o2)
                    D=K*(D0+du+dv)-2*(po*le*je+pe*lo*jo)
                    if not quartic(A,B,C,D,E,absL):return k,i,j,'quartic',(A,B,C,D,E,absL)
        return None
    leaves=depth=0
    def halves(seg):
        l,h,q,key=seg
        return (2*l,l+h,2*q,key),(l+h,2*h,2*q,key)
    def visit(s,t,e,n=0):
        nonlocal leaves,depth
        fail=test(s,t,e)
        if fail is None:
            leaves+=1
            depth=max(n,depth)
            return
        if n>=depth_limit:
            raise Unresolved('cell',e,s,t,fail)
        # Normalize the splitting scale near saturated endpoints.
        if (s[1]-s[0])*(210*t[2]-100*abs(t[0]+t[1])) >= (t[1]-t[0])*(210*s[2]-100*abs(s[0]+s[1])):
            for x in halves(s):visit(x,t,e,n+1)
        else:
            for x in halves(t):visit(s,x,e,n+1)
    try:
        for e in (-1,0,1):
            for i,s in enumerate(layers):
                for t in (layers if e==0 else layers[:i+1]):
                    visit(s,t,e)
        return leaves,depth
    finally:
        budget_at.cache_clear()
        choices.cache_clear()
        raw.cache_clear()
        side.cache_clear()

def prepare(t):
    need(all(type(t[k])==int for k in ('lo','hi','ml','mh','wl','wh')))
    a,b,ml,mh,wl,wh=(F(t[k],10000) for k in ('lo','hi','ml','mh','wl','wh'))
    need(0<a<=b<1 and 0<=ml<=mh<=1 and 0<=wl<=wh<=1)
    need(all(type(c)==int and abs(c)<1000 for c in t['cuts']))
    cuts=[F(c,1000) for c in t['cuts']]
    tick=[200,400,600,850,1000,1250,1500,2000]
    need(t.get('ticks',tick)==tick)
    need(all(type(v)==int for v in tick))
    ticks=[F(v,1000) for v in tick]
    ends=[]
    for name in ('left','right'):
        row=t[name][:74+len(cuts)]
        need(len(row)==74+len(cuts) and all(type(x)==int for x in row))
        need(min(row[20:22])>0)
        need(all(row[i]>=0 for i in range(20,len(row)) if i not in (32,33,34) and not 46<=i<66))
        need(all(row[i]==0 for i in (22,26,27,28,31)))
        ends.append([F(v,10**9) for v in row])
    need(a<b or ends[0]==ends[1])
    return a,b,*ends,wh,wl,mh,cuts,ticks

def audit(t,threshold,splits=3):
    need(type(threshold) in (int,F))
    a,b,L,R,wh,wl,mh,cuts,ticks=prepare(t)
    def rec(a,b,L,R,n):
        try:
            z,h=attempt(a,b,L,R,wh,wl,mh,cuts,ticks,F(threshold))
            return z,h,1
        except Unresolved:
            if a==b or not n:raise
        m=(a+b)/2
        p=[(x+y)/2 for x,y in zip(L,R)]
        u,r,c=rec(a,m,L,p,n-1)
        v,s,d=rec(m,b,p,R,n-1)
        return u+v,max(r,s),c+d
    return rec(a,b,L,R,splits)

def verify(t,threshold):
    try:
        audit(t,threshold)
        return True
    except Unresolved:
        return False

if __name__=='__main__':
    src=Path(sys.argv[1])
    t=json.loads(src.read_text(encoding='utf-8-sig'))
    threshold=F(sys.argv[2])
    start=perf_counter()
    counts=audit(t,threshold,int(sys.argv[3]) if len(sys.argv)>3 else 3)
    print('PASS',src.name,threshold,'leaves,depth,a-blocks',counts,'seconds',round(perf_counter()-start,3))
