"""Rational transfer of two endpoint spatial bounds to a full sqrt(W) interval."""
from fractions import Fraction as F
from pathlib import Path
from copy import deepcopy
import hashlib,sys,subprocess
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'flipplus'))
from transferplus import read,adjacent,kappa,loss,rootupper,ceil10
if not __debug__:raise RuntimeError("Disable -O")

sys.path.insert(0,str(here.parent/"span9"))
from ode import left,right
def norm_bound(l,u,wl,wh,L,H):
    # h'' - L h' + H h is diagonal on Walsh levels k >= 1.
    def err(k):
        x,y=sorted((l**(k-2),u**(k-2)))
        A=k*(k-1)-L*k*u+H*l*l
        B=k*(k-1)-L*k*l+H*u*u
        return y*max(abs(A),abs(B))
    assert 0<l<=u<1 and L>=0 and H>=0 and 0<=wl<=wh<=1
    n=192
    while (n+1)**2*u>n*n:n+=1
    # Majorize k(k-1) by k^2 for the geometric tail.
    tail=u**(n-2)*(n*n+L*n*u+H*u*u)
    m2=max([tail]+[err(k) for k in range(2,n)])**2
    return max(w*err(1)**2+(1-w)*m2 for w in (wl,wh))
def ode(l,u,wl,wh,L,H,c,t):
    # D'' - p D' + q D <= R
    L,H,c,t=map(F,(L,H,c,t))
    assert t>0 and c>=0
    Z=norm_bound(l,u,wl,wh,L,H)
    p=16*c+L
    q=72*c*c+F(9,2)*H+432/t
    B=((1+u)**9+(1-u)**9)/4
    B1=9*((1+l)**8-(1-l)**8)/4
    B2=18*((1+u)**7+(1-u)**7)
    R=B2-p*B1+q*B+F(9,4)*(t*Z+1024/t)
    return p,q,max(0,R)

def transfer4(a,al,ah,wl,wh,K,minimum):
    assert 0<al<=a<=ah<1 and K>=0 and 0<=wl<=wh<=1
    if al==a==ah:return F(0)
    opt=right(a,ah,wl,wh,K)
    d=ah-a
    if not d:return left(a,al,wl,wh,K,minimum)
    for L,H,c,t in [('8.5','0','.54','10.5'),('13','0','.525','6'),('24','0','.515','2.25'),('33','0','.51','1.3')]:
        p,q,R=ode(a,ah,wl,wh,L,H,c,t)
        if p*d+q*d*d/2>=1 or q*(d*d/2+K*d)>=1:continue
        opt=min(opt,R*(d*d/2+K*d))
    return max(left(a,al,wl,wh,K,minimum),opt)

def check(key,bl,bh,al=None,ah=None,minimum=False,
          digest=None,spatial=False,details=False):
    """m <= table.m, table.w <= W <= table.wh. All bounds are exact decimals or Fractions.
    Set spatial=True to execute the Node spatial proof. Otherwise assume bl,bh.
    Returns lower bound on D9
    (for ODE transport only valid as a lower bound if positive)."""
    table,data=read(here/(key+'.json'))
    a,m,w,p=table
    raw=(here/(key+'.json')).read_bytes()
    sha=hashlib.sha256(raw).hexdigest()
    if digest:assert sha==digest
    assert data.get('dummy') and data.get('gradcap') and data.get('adjacent')==1
    assert 0<=m<=1 and all(p[k]==0 for k in ['D','S4','S4t','LD'])
    bl,bh=map(F,(bl,bh))
    wl,wh,mlimit,rlimit=w,F(data['wh'],1000),m,F(1)
    assert data['skew'] and type(data['bound4']) is int
    al,ah=F(al or a),F(ah or a)
    assert 0<wl<=wh<=1 and min(mlimit,rlimit)>0 and min(bl,bh)>0
    cap2=m*m
    assert m*m<=wl
    exact=3+max(F(0),4/(1-a*a)-6)*m*m/wl
    assert exact<=F(data['bound4'],10**6)
    assert type(data['bound3']) is int and data['bound3']>0
    assert F(data['bound3'],10**6)**2>=4*a*a*m*m/((1-a*a)*wl)
    if spatial:
        for u,b in [(wl,bl),(wh,bh)]:
            assert u*1000==int(u*1000)
            assert b*10**8==int(b*10**8)
            target=f'{b.numerator//b.denominator}.{int(b*10**8)%10**8:08d}'
            args=['node','--single-threaded','--single-threaded-gc',str(here/'SkewSpace.js'),key,target,str(data['bound4']),str(int(u*1000))]
            proc=subprocess.run(args,capture_output=True,text=True)
            if proc.returncode:raise ValueError((args,proc.stdout,proc.stderr))
            assert ('hash '+sha) in proc.stdout and ('PASS '+key+' bound ') in proc.stdout
            print(proc.stdout.splitlines()[-1],"W",u,flush=True)
    # Only the u path survives.  The v path contributes zero.
    obj=deepcopy(data)
    for i in [2,3]:
        for j in range(6):
            obj['multipliers'][f'm{i}{j}']=0
    sl=max(F(0),adjacent.upper(obj,wl))
    sh=max(F(0),adjacent.upper(obj,wh))
    L=3*w-2*m*m
    H=sum(p[f'hg{t}']*F(t)**2 for t in ['0.2','0.4'])
    C=p['Z2']+p['Zu']+a*p['ZA']+p['m10']+a*p['m11']+a*a*p['m13']
    E=9*H*L-3*p['T4']
    M=max(F(0),-C+6*E*wl-90*H*wl*wl,-C+6*E*wh-90*H*wh*wh)
    if H>0 and wl<=E/(30*H)<=wh:M=max(M,-C+E*E/(10*H))
    R=6*H*cap2*wh
    # Use a shared spectral mass 1-wl. The spectral matrix is affine in sqrt(W).
    b0=bl-sl*(1-wl)-R*max(0,L-3*wl+2*cap2)
    b1=bh-sh*(1-wl)-R*max(0,L-3*wh+2*cap2)
    dist2=wl+wh-2/(rootupper(1/(wl*wh)))
    assert dist2>=0
    penalty=(M+3*R)*dist2
    base=min(b0,b1)
    if abs(b0-b1)<penalty:base=b0-(b0-b1+penalty)**2/(4*penalty)
    extra=transfer4(a,al,ah,wl,wh,kappa(table),minimum=minimum)
    b=base-extra
    if details:print(key, 'b0,b1,P,min,ODE,result',*[round(float(v),8) for v in (b0,b1,penalty,base,extra,b)],flush=True)
    return b

