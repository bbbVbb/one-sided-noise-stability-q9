"""Bound the full infinite spectrum at a fixed center by exact arithmetic."""
from transfer import read, D, F
import sys
def spectrum(tab,start=150):
    a,m,w,p=tab
    s=1-a*a
    assert start>=4 and a*start<=start-1
    bounds=[]
    for f in range(2):
        for k in range(2-f,start+2):
            i=2*f+k%2
            x=a**k
            y=s*(k-1+f)*x
            terms=(1,x,y,x*x,x*y,y*y)
            v=sum(p[f'm{i}{j}']*t for j,t in enumerate(terms) if k<start or j==0 or p[f'm{i}{j}']>0)
            if f==0 and k==3:v+=p['hg0.2']+p['hg0.4']
            bounds.append((v,f,k))
    return max(bounds)
def exact(key,start=150):
    return spectrum(read(key),start)
def ceil10(v,digits=10):
    n=10**digits
    return F(-((-v*n)//1),n)
if __name__=='__main__':
    for key in sys.argv[1:]:
        v,f,k=exact(key)
        print(key,ceil10(v),f,k)

