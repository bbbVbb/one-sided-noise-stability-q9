"""Read-only independent diagnostics for Proof9 center/powerC.py. Not a proof replay."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import pairwise
from math import comb,isqrt
import hashlib,json,sys,collections
root=Path(__file__).resolve().parents[1]
if (root/'Proof9').is_dir():root=root/'Proof9'
sys.path.insert(0,str(root))
from center import powerC as pc
def need(cond,*args):
    if not cond:raise ArithmeticError(*args)
def unique(pairs):
    d=dict(pairs);need(len(d)==len(pairs));return d
def load(file):
    t=json.loads(file.read_bytes(),object_pairs_hook=unique)
    mode=file.stem[0]
    n=74+(mode=='E')+len(t['cuts'])
    for k in ('left','right'):
        old=t[k]
        need(len(old)==n+5*t['dim']+2,file,k)
        need(all(type(i)==int for i in old) and old[35]>=0)
        if mode=='E':
            need(old[74]>=0 and t['mh']<=3000)
            t[k]=old[:74]+old[75:]
        need(t[k][74:74+len(t['cuts'])]==old[n-len(t['cuts']):n])
        need(t[k][74+len(t['cuts']):]==old[n:])
    pc.prepare(t)
    return t
def integer_log(x):
    # independent rational upper bound from atanh, no logarithm calls
    need(x>=1)
    k=0
    while x>=2:k+=1;x/=2
    def part(y):
        w=(y-1)/(y+1)
        return 2*(sum(w**i/i for i in range(1,60,2))+w**61/(61*(1-w*w)))
    return part(x)+k*part(Q(2))
def btest(a,h):
    t=abs(h)
    if t==1:return Q(0)
    # True admissible values by enclosing numerator and denominator in opposite directions
    xx=1-t
    x0=Q(2)/xx
    lo=integer_log(x0)-Q(1,10**25)
    ratio=(1+a)/(1-a)
    cap=min(1-t*t,1-t*t-(1-a)/(1+a)*(1+t)*(a-t),
            1-t*t-(a+Q(3,4))/(1-a)*(1-t)*(t-a),
            4*a/(1-a*a)/integer_log(ratio)*xx*xx*lo)
    need(cap>=0)
    return Q(isqrt((cap*10**22)//1),10**11)
def direct(a,kl,wl,wh,mh,cuts,p,e,u,v,L,je,jo,bu,bv):
    o=1-e*e
    y,z=(u+v)/2,(u-v)/2
    r=a*a;s=1-r
    X=[Q(0)]*(74+len(cuts))
    X[:13]=[1,y,e,je,y*y,z*z,e*y,o*z,e*e,y*je,z*jo,e*je,o*jo]
    X[15:22]=[L**2,L*o,L*z,L*jo,L**2*(y-r*e),je*je,jo*jo]
    X[23]=abs(L)
    X[24]=L*y*z
    X[30]=e*e*L*L
    X[33:38]=[L**2*(je-s*y),L**3*(z-a**3*o-a*s*L),L**4,L*(y*jo-z*je),-s*r*r*L**4]
    for i,b in enumerate((200,400,600,850,1000,1250,1500,2000),38):
        q=Q(b,1000)
        X[i]=2*q*(L**4-o*L**3)-3*q*q*(3*wl-2*mh*mh)*L**4
    for i,(k,t) in enumerate(zip((o*y,e*z,o*je,e*jo,y*z,z*je,y*jo),(r,a,s*r,0,a**3,s*a**3,0)),46):
        X[i]=L*k-e*t*L*L
    X[53:66]=[L*L*u0 for u0 in (e*e,o*o,e*y,o*z,y*y,z*z,L*L,L*o,e,e*je,o*jo,y*je,z*jo)]
    for k in range(66,74):
        X[k]=(-1 if k%2==0 else 1)*(L**4*(y-r*r*e)-r*s*(3*(wh+wl)-4*mh*mh)*e*L*L)
    for h,H,j,b in ((u,v,je+jo,bu),(v,u,je-jo,bv)):
        residual=1-h*h-b*b
        X[13]+=residual/2
        X[14]+=(2*r*h*residual+(1+r)*h**3+j*h*h)/2
        X[24]-=kl*(1+h)*b/2
        X[32]+=(1+h)**8*(s*h+j)/2
        X[36]-=s*kl*(1+H)*b/2
        X[37]+=(3*r*h*h*residual-3*r*h*h+(1+2*r)*h**4+j*h**3)/2
        for i,c in enumerate(cuts,74):
            sign=1 if c>=0 else -1
            pos=max(Q(0),sign*(h-c))
            X[i]+=((s*h+j)*sign*pos**2-2*r*b*b*pos)/(2*(1-abs(c))**2)
    need(len(X)==len(p))
    return ((1+a)**9+(1-a)**9-(1+u)**9-(1+v)**9)/4+7*y+sum(q*w for q,w in zip(X,p))
def point(t,name):
    # Only 2 of the switch intervals, no change to any coefficient or inequality.
    a,b,left,right,wh,wl,mh,cuts,ticks=pc.prepare(t)
    need(a<b and a>=Q(2,5))
    S=10**13
    threshold=-10**6
    original=pc.quartic
    oldpairs=pc.pairwise
    acc={}
    def weights(n,p,q):
        return [comb(n,i)*p**i*(q-p)**(n-i) for i in range(n+1)]
    grid=[weights(8,2,5),weights(9,1,3),weights(9,3,7)]
    def choose(p):
        arr=list(pairwise(p))
        # interiors of extreme subintervals hit both signs and the active hinges
        return [arr[0],arr[-1]]
    def intercept(A,B,C,D,E,T):
        r=sys._getframe(1).f_locals
        K,pe,po,j,o,l,n,s,t0=(r[q] for q in ('K','pe','po','je','jo','le','lo','e2','o2'))
        need(K==4*pe*po and pe>0 and po>0)
        # Undo the two completed squares independently.
        h=[E,D,C,B,A]
        for scale,co in ((po,(j,l,s)),(pe,(o,n,t0))):
            for i,c in enumerate(co):
                for k,q in enumerate(co):h[i+k]+=scale*c*q
        need(all(x%K==0 for x in h+[T]))
        extra=r['extra']
        rec=[z//K for z in h]+[T//K,pe,po,j,l,s,o,n,t0,extra]
        idx=tuple(r[q] for q in ('e','seg','t'))
        cnt,out=acc.setdefault(idx,[0,[0]*len(rec)])
        p=grid[0][r['k']]*grid[1][r['i']]*grid[2][r['j']]
        for index,z0 in enumerate(rec):out[index]+=p*z0
        acc[idx][0]+=1
        return original(A,B,C,D,E,T)
    try:
        pc.pairwise=choose;pc.quartic=intercept
        pc.attempt(a,b,left,right,wh,wl,mh,cuts,ticks,Q(threshold),depth_limit=0)
    finally:
        pc.pairwise=oldpairs;pc.quartic=original
    need(len(acc)==10,name,len(acc))
    x=Q(2,5);aa=a+(b-a)*x
    def kappa(t):return Q(isqrt((S*S*t*t*wh/(1-t*t))//1)+1,S)
    K0=(1-x)*kappa(a)+x*kappa(b)
    p=[u+x*(v-u) for u,v in zip(left,right)]
    for (e,l,h),(cnt,z) in acc.items():
        need(cnt==900,(name,cnt))
        u=Q(2*l[0]+l[1],3*l[2]);v=Q(4*h[0]+3*h[1],7*h[2])
        q=[Q(r,5**8*3**9*7**9*S) for r in z]
        bu,bv=btest(aa,u),btest(aa,v)
        for L,je,jo in [(Q(0),Q(0),Q(0)),(Q(-7,5),Q(-9,7),Q(4,9)),(Q(8,9),Q(11,5),Q(-7,6)),(Q(37),Q(-29),Q(17))]:
            observed=sum(c*L**i for i,c in enumerate(q[:5]))+q[5]*abs(L)
            observed+=q[6]*je**2+q[7]*jo**2+sum((je*q[8+i]+jo*q[11+i])*L**i for i in range(3))
            exact=direct(aa,K0,wl,wh,mh,cuts,p,e,u,v,L,je,jo,Q(0),Q(0))-threshold
            raw=observed+q[-1]+Q(800,S)*(1+L**4)
            tol=(12*sum(abs(L)**i for i in range(5))+abs(L)+2*(je**2+jo**2)+3*(abs(je)+abs(jo))*(1+abs(L)+L*L))/S
            need(abs(raw-exact)<=tol,name,e,raw-exact,tol)
            for b0,b1 in ((bu,bv),(bu,Q(0)),(Q(0),bv)):
                val=direct(aa,K0,wl,wh,mh,cuts,p,e,u,v,L,je,jo,b0,b1)-threshold
                need(val>=observed,name,e,'cost',val-observed)
    print('diagnostic',name,'cells',len(acc),'controls',900*len(acc),'budget and raw checks passed',flush=True)
def synth():
    cuts=[-321,0,277]
    def vec(seed):
        p=[(i*521123+seed*15423+10**6)*(-1 if (i+seed)%4==0 else 1) for i in range(74+len(cuts))]
        for i in range(20,len(p)):
            if i not in (32,33,34) and not 46<=i<66:p[i]=abs(p[i])
        for i in (22,26,27,28,31):p[i]=0
        p[20]=p[21]=p[35]=40*10**9
        return p
    return dict(lo=4380,hi=8444,ml=0,mh=3000,wl=6010,wh=6730,cuts=cuts,left=vec(1),right=vec(2))
if __name__=='__main__':
    files=sorted((root/'middle').glob('*.json'))
    by=collections.Counter()
    data={}
    for file in files:
        t=load(file);data[file.name]=t
        by[file.stem[0]]+=1
    print('table structure PASS',dict(by),'minimum p35',min(t[k][35] for t in data.values() for k in ('left','right')))
    R=list(data.values())
    need(by=={'D':95,'E':35})
    need(all(v['ml']==0 and v['mh']==3000 for v in R))
    aa=sorted({v[k] for v in R for k in ('lo','hi')})
    ww=sorted({v[k] for v in R for k in ('wl','wh')})
    need((aa[0],aa[-1],ww[0],ww[-1])==(4250,8500,5200,6770))
    need(all(any(v['lo']<=x<y<=v['hi'] and v['wl']<=l<h<=v['wh'] for v in R)
             for x,y in pairwise(aa) for l,h in pairwise(ww)))
    print('closed boxes', (len(aa)-1)*(len(ww)-1), 'coverage PASS')
    print('table digest',hashlib.sha256(b''.join(f.name.encode()+hashlib.sha256(f.read_bytes()).digest() for f in files)).hexdigest())
    point(synth(),'synthetic')
    for kind in ('D','E'):
        pool=[(n,t) for n,t in data.items() if n[0]==kind]
        n,t=max(pool,key=lambda it:it[1]['hi']-it[1]['lo'])
        point(t,n)
def positive_ray(A,B,C,D,E):
    # For accepted inputs check absence of roots after a positive perturbation.
    u=[Q(E)+Q(1,10**9),Q(D),Q(C),Q(B),Q(A)]
    v=[u[i]*i for i in range(1,5)]
    seq=[u,v]
    while len(v)>1:
        r=u.copy()
        while len(r)>=len(v):
            m=r[-1]/v[-1]
            for j in range(1,len(v)+1):r[-j]-=m*v[-j]
            while r and r[-1]==0:r.pop()
        if not r:break
        u,v=v,[-x for x in r]
        seq.append(v)
    def changes(vals):
        w=[x>0 for x in vals if x]
        return sum(x!=y for x,y in pairwise(w))
    return changes(v[0] for v in seq)==changes(v[-1] for v in seq)
def sturm():
    from itertools import product
    n=ok=0
    for a,b,c,d,e,t in product([1,2],range(-3,4),range(-3,4),range(-3,4),range(4),range(4)):
        n+=1
        if pc.quartic(a,b,c,d,e,t):
            ok+=1
            for s in (1,-1):need(positive_ray(a,s*b,c,s*d+t,e),'ray',a,b,c,d,e,t)
    need(not pc.quartic(1,-100,1,4,3,1),'remote negative')
    print('quartic sample',n,'cases',ok,'accepted cases checked by exact independent perturbation')
if __name__=='__main__':sturm()

