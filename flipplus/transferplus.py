"""Exact spectra and parameter deductions for flipplus tables. No spatial assertion."""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
import sys,json
D=Path(__file__).resolve().parent
for mod in ('orbitplus','flip','span9'):sys.path.insert(0,str(D.parent/mod))
import path as adjacent
from transfer import price,rootupper
from bridge import kappa
from arc import correction
from spectral import ceil10
from ode import loss
if not __debug__:raise RuntimeError("No -O")
def stein(a,r):
    """Uniform error from edge/SteinPlus.md (9), r=max |c_i| / sqrt(V)."""
    a,r=map(F,(a,r))
    s=1-a*a
    b=r*rootupper(1/s)
    L=((1+a)**3-3*s*(1+a)+2*s*rootupper(s))/6
    A=a*b
    F4=1+8*b*(F('2.42')+4*b)
    M=F('.74')*a*b+F('2.51')*b*b
    c0=r*r/2+b*b*L*F4/2
    c1=(F(1,6)+M)*A+b*b*F4*(a*(1+a*a)-L)/4
    c2=A*A/2-b*b*F4*(a*a+L/2)/2
    fixed=max(c0,c0+c1+c2)
    if c2<0 and 0<c1<-2*c2:fixed=c0-c1*c1/(4*c2)
    return fixed
def read(name):
    tok=D/f'{name}.json' if isinstance(name,str) and not name.endswith('.json') else name
    data=adjacent.load(tok)
    tab=(*(F(data[k],data['unit']) for k in ('a','m','w')),{k:F(v,data['scale']) for k,v in data['multipliers'].items()})
    a,m,w,p=tab
    assert 0<=m<=F('0.6') and all(p[k]==0 for k in ['D','S4','S4t','LD'])
    return tab,data
def interval(name,ml,mh,wl,wh,al=None,ah=None,n=2,noise='direct'):
    ml,mh,wl,wh=map(F,(ml,mh,wl,wh))
    tab,data=read(name)
    a,m,w,p=tab
    al,ah=F(al or a),F(ah or a)
    vlo,vhi=wl-mh*mh,wh-ml*ml
    assert vlo>0
    eps=stein(a,min(mh,1-ml,F(1,2))*rootupper(1/vlo)) if data.get('gradcap') else F(0)
    bound=max(F(0),adjacent.upper(data,vhi))
    def parts(lo,hi):
        if lo==hi:return [(lo,hi)]
        pts=[lo+(hi-lo)*i/n for i in range(n+1)]
        return list(zip(pts,pts[1:]))
    extra=correction(tab,al,ah,wl,wh) if noise=='direct' else loss(a,al,ah,wl,wh,kappa(tab),minimum=(noise=='minimum'))
    # For the direct correction, the final right side is a bound on D9.
    # For the ODE correction the result is a numerical lower bound whenever the final difference is positive.
    cost=extra+max(price(tab,x,y,z,t,True)+(1-z)*bound for x,y in parts(ml,mh) for z,t in parts(wl,wh))
    return eps,bound,cost
if __name__=='__main__':
    for name in sys.argv[1:]:
        (a,m,w,p),data=read(name)
        for d in (F(0),F('.0001'),F('.001'),F('.002'),F('.005'),F('.01')):
            eps,bound,cost=interval(data,m-d,m+d,w-d,w+d)
            print(name,float(d),*[('%.10f'%float(ceil10(x))) for x in [eps,bound,cost]])

