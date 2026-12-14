"""Quadratic-width interpolation of two fixed-parameter bounds for stationary points."""
from arc import *
def third(a,wl,wh):
    x,y=magnitudes(a)
    k=3
    while a*(k+1)>k-2:k+=1
    z=k*(k-1)*(k-2)*a**(k-3)
    j=2
    while a*a*(j+1)**3>j**3:j+=1
    q=j**3*a**(2*j-2)
    U=max(w+(1-w)*x*x for w in (wl,wh))
    G=max(w+(1-w)*q for w in (wl,wh))
    T=9*G/(1-a*a)
    return (126*((1+a)**6-(1-a)**6)+252*64*rootupper(U*T)
            +108*128*rootupper(U*(1-wl))*y+576*rootupper(1-wl)*z)
def kappa(tab):
    a,m,w,p=tab
    return 2*a*(1-a*a)*p['St']/9
def loss(al,ah,ql,qh,wl,wh):
    """Rational loss in addition to both endpoint charges on m,w and spectra.
       ql,qh are the two coefficients of -D' in D-qD'>=b."""
    al,ah,ql,qh,wl,wh=map(F,(al,ah,ql,qh,wl,wh))
    assert 0<al<=ah<1 and 0<=wl<=wh<=1 and ql*qh>=0
    d=ah-al
    small,big=sorted([abs(ql),abs(qh)])
    B=curvature(al,ah,wl,wh)[0]
    trivial=B*d*d/2
    if small==0:return trivial
    T=third(ah,wl,wh)
    return min(trivial,B*d*d*big/(8*small))+T*d*d*big/8
def bound(key1,key2,b1,b2,ml,mh,wl,wh):
    """Return a lower bound given rigorous spatial lower bounds b1,b2."""
    t1,t2=read(key1),read(key2)
    bc=[F(b)-charge3(key,t[0],t[0],ml,mh,wl,wh) for t,b,key in [(t1,b1,key1),(t2,b2,key2)]]
    return min(bc)-loss(t1[0],t2[0],kappa(t1),kappa(t2),wl,wh)
if __name__=='__main__':
    for key in sys.argv[1:]:
        t=read(key)
        a,m,w,p=t
        q=kappa(t)
        print(key,end=' ')
        for d in [F(1,1000),F(1,500),F(1,200)]:
            print('%.7g'%float(loss(a,a+d,q,q,w-F(1,1000),w+F(1,1000))),end=' ')
        print()
