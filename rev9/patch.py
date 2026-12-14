"""Mixed-exponential extension for d in [.15,.18], a in [.28,.32]."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'near9'))
from near9mix import (N,W,E,Q,check,prod,sp,cover,halves,atanh2,
                   factorial,comb,lru_cache,Path,json,spatial,price_check)
def verify(a0,a1,v0,v1,verbose=False):
    check(type(a0) is int and type(a1) is int and 28*N//100<=a0<a1<=32*N//100)
    for v in (v0,v1):
        check(len(v)==10 and all(type(x) is int for x in v))
        check(min(v[6:])>=0)
    a=(a0,a1); p=(N-a0,N-a1); q=(N+a0,N+a1)
    C=[]
    for j in range(10):
        z=prod(*((p,)*j+(q,)*(9-j))); y=prod(*((q,)*j+(p,)*(9-j)))
        C.append([(u+v)*comb(9,j)*(W//2) for u,v in zip(z,y)])
    F=list(zip(*C))
    vec=list(zip(v0,v1))
    lin=[prod(v) for v in vec]
    aU=[prod(v,a) for v in vec]
    a2U=[prod(v,a,a) for v in vec]
    a3U=[prod(v,a,a,a) for v in vec]
    margin=prod(p)
    results=[]
    bases={15:[],18:[]};plus=[]
    for i in range(10):
        z=[v[i]*N**9 for v in lin]
        A=[v[i]*N**8 for v in aU]; R=[v[i]*N**7 for v in a2U]
        D=[v[i]*N**6 for v in a3U]
        # after multiplication by 1000
        L0=1000*(sum(z[1:5])+margin[i]*(W//100)*N**8)+430*sum(R[j]-D[j] for j in (6,7))
        L1=1000*sum(z[j]-R[j] for j in (6,7))+250*(z[8]-A[8])
        norm=252//comb(9,i)
        for d in (15,18):
            bases[d].append(norm*(10000000*z[0]+100*d*L0+d*d*L1))
        plus.append(norm*10000000*z[9])
        results.append((F[i],z,A,R))
    for d in (15,18):
        if not price_check(d,a0,a1,bases[d],plus):
            if verbose:print("price fail",a0,a1,d)
            return 0
    count=0
    for i,x in enumerate(results):
        for bc,rows in enumerate(spatial(*x)):
            n=cover(rows)
            if not n:
                if verbose:print("point fail",a0,a1,i,bc)
                return 0
            count+=n
    return count

def allchecks(data):
    check(data[0][0]==28*N//100 and data[-1][0]==32*N//100)
    count=0
    for (a0,v0),(a1,v1) in zip(data,data[1:]):
        n=verify(a0,a1,v0,v1,True)
        check(n>0)
        count+=n
    print("Distance 15-18 percent, parameter intervals",len(data)-1,"spatial leaves",count)
if __name__=="__main__":
    allchecks(json.loads(Path(__file__).with_name('patch_table.json').read_text()))
    print("Ninth moment low correlation band verified.")




