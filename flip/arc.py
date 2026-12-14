"""Strict rational transport from a fixed-a dual to nearby stationary points."""
from transfer import read, price, rootupper, F
from spectral import spectrum,ceil10
import sys
def magnitudes(a):
    """Peak derivative multipliers of a^k over k >= 2."""
    assert 0<a<1
    k=2
    while a*(k+1)>k:k+=1
    x=k*a**(k-1)
    j=2
    while a*(j+1)>j-1:j+=1
    y=j*(j-1)*a**(j-2)
    return x,y
def curvature(al,ah,wl,wh):
    x,y=magnitudes(ah)
    z=max(wl+(1-wl)*x*x,wh+(1-wh)*x*x)
    r=576*y*rootupper(1-wl)
    B=18*((1+ah)**7+(1-ah)**7)+r
    C=max(0,4608*z+r-18*((1+al)**7+(1-al)**7))
    return B,C
def correction(tab,al,ah,wl,wh):
    """If a stationary point lies in this interval, subtract this additionally."""
    a,m,w,p=tab
    al,ah,wl,wh=map(F,(al,ah,wl,wh))
    assert 0<=al<=a<=ah<1 and 0<=wl<=wh<=1
    k=2*a*(1-a*a)*p['St']/9
    def loss(d,c,lo,hi):
        if d==0:return F(0)
        B,C=curvature(lo,hi,wl,wh)
        ip=(max(F(0),d-c)**2-max(F(0),-c)**2)/2
        im=(max(F(0),c)**2-max(F(0),c-d)**2)/2
        return B*ip+C*im
    return max(loss(a-al,k,al,a),loss(ah-a,-k,a,ah))
def charge3(key,al,ah,ml,mh,wl,wh):
    """Total deduction, including infinite spectrum. Subtract once from spatial lower bound."""
    tab=read(key)
    return (price(tab,ml,mh,wl,wh)+correction(tab,al,ah,wl,wh)
            +(1-F(wl))*max(0,spectrum(tab)[0]))
if __name__=='__main__':
    for key in sys.argv[1:]:
        tab=read(key)
        a,m,w,p=tab
        d=F(1,1000)
        print(key,'cost(m,w,spec) =',ceil10(charge3(key,a,a,m-d,m+d,w-d,w+d)),end=' ')
        for h in (F(1,100000),F(1,10000),F(1,1000)):
            print('%.8g'%float(correction(tab,a-h,a+h,w-d,w+d)),end=' ')
        print()
