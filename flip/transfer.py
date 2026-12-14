"""Strict rational transfer from a frozen level-6 center. See Transfer.md."""
from fractions import Fraction as F
from pathlib import Path
import math,sys,json
D=Path(__file__).resolve().parent
def rootupper(z):
    z=F(z)
    t=10**20
    assert z>=0
    return F(math.isqrt((z.numerator*t*t)//z.denominator)+1,t)
def read(key):
    tab=json.loads((D/(key+'.json')).read_text())
    assert tab['level']==6 and tab['order']==9
    p={k:F(v,tab['scale']) for k,v in tab['multipliers'].items()}
    for k,v in p.items():
        if k.startswith(('D','LD','S4','T4','hg','N','W','mix','grad','cut')):assert v>=0
    return *(F(tab[k],tab['unit']) for k in ('a','m','w')),p
def price(tab,ml,mh,wl,wh,tight=False):
    """Returns rational upper bound on E[spatial(frozen)-spatial(actual)].
    If tight=True, some gradient multipliers in spatial(actual) are rescaled,
    as explained in Transfer.md. This has no effect on the spectrum.
    The caller must subtract the spectral term separately, using actual mass.
    """
    a,m,w,p=tab
    ml,mh,wl,wh=map(F,(ml,mh,wl,wh))
    r=a*a;s=1-r
    V=w-m*m
    vl,vh=wl-mh*mh,wh-ml*ml
    assert F(2,5)<=a<1 and 0<V and 0<=ml<=mh<=1 and 0<=vl<=vh and wh<=1
    xx=(ml-m,mh-m);yy=(wl-w,wh-w)
    ex=max(map(abs,xx));ev=max(abs(vl-V),abs(vh-V))
    c=min(m,1-m);ch=min(mh,1-ml,F(1,2))
    L=3*V-2*c*c
    h=sum(t*t*p['hg'+k] for t,k in [(F(1,5),'0.2'),(F(2,5),'0.4')])
    # Mean, tail variance, square of m, mV, xV, V^2, V^3
    A=p['v']+p['B']-2*p['D']
    B=p['Z2']+p['Zu']+a*p['ZA']+p['m10']+a*p['m11']+r*p['m13']-2*p['D']
    C=p['m20']+p['m21']+p['m23']
    D=s*p['Z2B']
    E=-2*s*p['Z2Q']
    G=3*(p['T4']-s*r*r*p['S4t'])-9*h*L
    H=6*h
    # Bv + Cx are the first-order terms in (v,x), with v=y-2mx-x^2
    Bv=B+D*m+2*G*V+3*H*V*V
    Cx=A+2*C*m+(D+E)*V
    R=max(C-Bv,0)*ex**2+abs(D+E)*ex*ev+max(G+3*H*V,0)*ev**2+H*ev**3
    # Difference of L, bounding sum c_i^4 <= min(ch^2*vh,vh^2)
    R+=H*max(0,L-3*vl+2*ch**2)*vh*min(vh,ch**2)
    # LD: e^2 is a 0/1 variable whose expectation is at most 1-w_actual
    ld=p['LD']
    if ld:
        q=max(0,1-wl)
        R+=ld*(2*ex*rootupper(q*wh)+ex**2*q)
        d=F(49,10)
        e0=min(vl,V)*d
        exp_upper=1/sum(e0**i/math.factorial(i) for i in range(8))
        R+=ld*exp_upper*(max(0,mh-F(1,2))-max(0,m-F(1,2))+max(0,m-F(1,2))*d*max(0,V-vl)) if mh>=m else ld*exp_upper*max(0,m-F(1,2))*d*max(0,V-vl)
    # Delta K <= a/(2 sqrt(sV)) v if v>=0; otherwise the charge <= 0.
    def mean1(t):
        return 1+a*t*(mh if t>0 else ml)
    cost=a*rootupper(1/(s*V))/2
    slope=F(0)
    def opt(h,width):
        ordinary=cost*h
        return min(ordinary,width*rootupper(1/V)/4) if tight else ordinary
    for k,b in p.items():
        if not b:continue
        if k.startswith('N'):slope+=b*opt(1,2)
        if k.startswith('W'):
            x,u=map(int,k[1:].split(','))
            slope+=b*opt(mean1(u*x),2)
        if k.startswith('mix'):
            x,u=map(int,k[3:].split(','))
            slope+=cost*b*mean1(x if u==0 else -x)
        if k.startswith('grad'):
            x,t=map(F,k[4:].split(','))
            slope+=b*opt((1-abs(t))*mean1(x if t>=0 else -x),(1-abs(t))**2)
    kmax=slope
    # The maximum of the two affine forms is convex and maximized at corners.
    return R+max((Cx-2*m*(Bv+k))*x+(Bv+k-ld)*y for k in (0,kmax) for x in xx for y in yy)
def charge(key,ml,mh,wl,wh):
    return price(read(key),ml,mh,wl,wh)
if __name__=='__main__':
    for key in sys.argv[1:]:
        tab=read(key)
        a,m,w,p=tab
        print(key,end=' ')
        for d in [F(1,10000),F(1,1000),F(1,500),F(1,200),F(1,100)]:
            print('%.7g'%float(price(tab,m-d,m+d,w-d,w+d)),end=' ')
        print()
