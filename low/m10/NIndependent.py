"""Alternative exact bridge between the seven pinned centers.
Uses verify4 only for its fixed-center lower bounds and the independent
cost check's single-point spectral routine. All transport is reconstructed.
"""
from pathlib import Path
from math import isqrt,comb
from fractions import Fraction as Q
import hashlib,json,ast,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'span9'))
import verify4
verify4.here=here
if not __debug__:raise RuntimeError('assertions required for verify4')
def need(x,*details):
    if not x:raise ArithmeticError(*details)

low,high=Q('.52'),Q('.61')
def upper(x):
    n=10**18
    return Q(1+isqrt(x.numerator*n*n//x.denominator),n)
def mag(u):
    need(0<u<=Q('.88'))
    # At k>=64 all four terms decrease by the ratio tests.
    k=64
    need((k+1)*u<=k-2 and (k+1)**3*u*u<=k**3)
    x=max(i*u**(i-1) for i in range(2,k+1))
    y=max(i*(i-1)*u**(i-2) for i in range(2,k+1))
    z=max(i*(i-1)*(i-2)*u**(i-3) for i in range(3,k+1))
    g=max(i**3*u**(2*i-2) for i in range(2,k+1))
    need(x>=1 and g>=1)
    return low+(1-low)*x*x,low+(1-low)*g,y,z

def M(u,factor):
    U,G,y,z=mag(u)
    C5=Q(12,7)**6*Q(2,7)
    C6sq=Q(13,7)**13/7
    j=factor*u*C5*U/(1-u*u)+2*upper(C6sq*U*G/(1-u*u))
    m=252*j+13824*y*upper(U*(1-low))+576*z*upper(1-low)
    return -((-m)//1)
def row_check(row):
    n,name,b,c,sha=row
    path=here/(name+'.json')
    raw=path.read_bytes()
    need(hashlib.sha256(raw).hexdigest()==sha)
    d=json.loads(raw)
    need((d['a'],d['m'],d['w'],d['wh'],d['scale'],d['order'],d['unit'])==(n,300,520,610,10**9,9,1000))
    a=Q(n,1000);s=1-a*a
    p={k:Q(t,10**9) for k,t in d['multipliers'].items()}
    need(d['dummy'] and d['gradcap'] and d['adjacent']==1 and d['fourth'])
    need(Q(d['bound4'],10**6)>=3+max(0,4/s-6)*Q('.09')/low)
    k=2*a*s*p['St']/9
    need(k>0)
    # Reconstruct the cost transfer with an independent derivative maximum.
    ans=verify4.check(name,b,c,digest=sha,details=False)
    for i in [2,3]:
        for j in range(6):d['multipliers'][f'm{i}{j}']=0
    cost0=max(0,verify4.adjacent.upper(d,low))*(1-low)
    cost1=max(0,verify4.adjacent.upper(d,high))*(1-low)
    H=(p['hg0.2']+4*p['hg0.4'])/25
    C=p['Z2']+p['Zu']+a*p['ZA']+p['m10']+a*p['m11']+a*a*p['m13']
    E=9*H*(3*low-Q('.18'))-3*p['T4']
    R=6*H*Q('.09')*high
    need(H>=0)
    pts=[low,high]
    if H:pts.append(min(high,max(low,E/(30*H))))
    V=max([Q(0)]+[-C+6*E*w-90*H*w*w for w in pts])
    floor=(isqrt(10**36*(low*high).numerator//(low*high).denominator))
    pen=(V+3*R)*(low+high-2*Q(floor,10**18))
    base0=Q(b)-cost0;base1=Q(c)-cost1
    values=[base0,base1]
    if pen:
        t=max(0,min(1,(pen+base0-base1)/(2*pen)))
        values.append((1-t)*base0+t*base1-pen*t*(1-t))
    independent=min(values)
    need(abs(independent-ans)<Q(1,10**10),'centers disagree')
    bound=(min(ans,independent)*10**6//1)/Q(10**6)
    print('center',n,'lower',bound,'kappa',k,flush=True)
    return a,k,bound
def bridge(left,right,factor,n=16):
    l,k,b=left
    r,q,c=right
    d=r-l
    need(0<d<=q and k>0)
    h=M(r,factor)
    # (A+B)(D*-.01) >= F(t).  F has degree at most 5.
    def F(t):
        v=1-t
        A=v*(q-v*d/2)
        B=t*(k+t*d/2)
        return A*(b-Q('.01')-h*d*d*t*t*(k/2+t*d/6))+B*(c-Q('.01')-h*d*d*v*v*(q/2-v*d/6))
    def coeff(i):
        # Bernstein coefficients on each
        # interval using exact Lagrange interpolation at 6 points.
        vals=[F(Q(5*i+j,5*n)) for j in range(6)]
        controls=[Q(0)]*6
        for j,z in enumerate(vals):
            x=[Q(1)]
            for r0 in range(6):
                if r0==j:continue
                x=[(-r0*a+(5-r0)*b0)/Q(j-r0) for a,b0 in zip(x+[0],[0]+x)]
            for q0,c0 in enumerate(x):controls[q0]+=c0*z/comb(5,q0)
        return min(controls)
    return h,min(coeff(i) for i in range(n))
def run():
    t=ast.parse((here/'NT.py').read_text(encoding='utf-8-sig')).body[0]
    rows=ast.literal_eval(t.value)
    need([x[0] for x in rows]==list(range(850,881,5)))
    print('NT.py sha256',hashlib.sha256((here/'NT.py').read_bytes()).hexdigest(),flush=True)
    vals=list(map(row_check,rows))
    for scale in (12,6):
        passed=True
        for l,r in zip(vals,vals[1:]):
            m,z=bridge(l,r,scale)
            print('scale',scale,'left',l[0],'M',m,'lower x1e9 floor',z*10**9//1,flush=True)
            passed=passed and z>0
        print('ALL BRIDGES',scale,passed,flush=True)
        need(passed,'stationary bridge failure')
if __name__=='__main__':run()

