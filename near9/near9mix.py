"""Mixed-exponential certificate for .15 <= delta <= .20 and .19 <= a <= .28."""
from near9 import (N,W,E,Q,check,prod,sp,cover,halves,atanh2,
                   factorial,comb,lru_cache,Path,json)
from near9plus import eneg

@lru_cache(None)
def price(d,a):
    # E*[delta+(1-2delta)*exp(-8r)+delta*exp(-18r)]^(1/r), upper
    s=eneg(8*a*a*E//(N*N))
    t=eneg(18*a*a*E//(N*N))
    q=Q(d*E+(100-2*d)*s+d*t,100*E)
    check(Q(0)<q<=1)
    L=Q(0)
    while q<Q(1,2):
        q*=2
        L+=atanh2(Q(1,3))
    L+=atanh2((1-q)/(1+q))
    return eneg(int(L*E*N*N/(a*a)))


@lru_cache(None)
def lower(lam,j):
    # x=(j+s)/4. Lower bound to exp(lam*(x-1)).
    t=Q(lam*(4-j),4)
    check(0<t<=10)
    denom=sum(t**i/factorial(i) for i in range(45))+t**44/factorial(44)
    return [int(E*sum(Q(lam,4)**b*comb(i,b)/(comb(9,b)*factorial(b)) for b in range(i+1))/denom) for i in range(10)]

def quarters(rows):
    # Split first coordinate into four (extra scale 2^18).
    parts=[rows]
    for _ in range(2):
        more=[]
        for last in parts:
            left,right=zip(*(halves(r) for r in zip(*last)))
            more.extend((list(zip(*left)),list(zip(*right))))
        parts=more
    return parts

def spatial(F,z,A,R):
    # z = alpha, k, l, K, H, kH-lK, uK,uH, v, w
    # A, R give the same controls multiplied by a and r before conversion.
    # Overall extra scale 4 * 252^2
    w=4*252**2*z[9]
    for b,c in ((0,0),(0,1),(1,0),(1,1)):
        const=4*(z[0]+b*z[1]+c*z[2]+F[0])
        X=4*(z[3]-c*z[5]-b*R[6])-(4*b-6*c)*A[8]
        Y=4*(z[4]+b*z[5]-c*R[7])+(6*b-9*c)*A[8]
        XX=4*(z[6]+z[8])
        YY=4*z[7]+9*z[8]
        XY=-12*z[8]
        rows=[]
        for i in range(10):
            line=[]
            for j in range(10):
                cost=252**2*const+252*(X*sp[i][1]+Y*sp[j][1]+XX*sp[i][2]+YY*sp[j][2])+XY*sp[i][1]*sp[j][1]
                cost-=4*sum(F[t]*sp[i][t]*sp[9-j][9-t] for t in range(j,i+1))
                line.append(cost)
            rows.append(line)

        for k,chunk in enumerate(quarters(rows)):
            L=lower(8,k)
            for h,tr in enumerate(quarters(list(zip(*chunk)))):
                U=lower(10,3-h)
                yield [[val*E*E+(w*L[i]*U[9-j]<<36) for j,val in enumerate(row)] for i,row in enumerate(zip(*tr))]

def price_check(d,left,right,base,plus,depth=0):
    end=(right+(1<<depth)-1)>>depth
    P=price(d,end)
    if all(b*E+x*P<=0 for b,x in zip(base,plus)):
        return True
    if depth>=16:return False
    a,b=halves(base)
    c,e=halves(plus)
    return (price_check(d,2*left,left+right,a,c,depth+1)
        and price_check(d,left+right,2*right,b,e,depth+1))

def verify(a0,a1,v0,v1,verbose=False):
    check(type(a0) is int and type(a1) is int and 19*N//100<=a0<a1<=28*N//100)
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
    bases={15:[],20:[]};plus=[]
    for i in range(10):
        z=[v[i]*N**9 for v in lin]
        A=[v[i]*N**8 for v in aU]; R=[v[i]*N**7 for v in a2U]
        D=[v[i]*N**6 for v in a3U]
        # after multiplication by 1000
        L0=1000*(sum(z[1:5])+margin[i]*(W//100)*N**8)+500*sum(R[j]-D[j] for j in (6,7))
        L1=1000*sum(z[j]-R[j] for j in (6,7))+250*(z[8]-A[8])
        norm=252//comb(9,i)
        for d in (15,20):
            bases[d].append(norm*(10000000*z[0]+100*d*L0+d*d*L1))
        plus.append(norm*10000000*z[9])
        results.append((F[i],z,A,R))
    for d in (15,20):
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
    check(data[0][0]==19*N//100 and data[-1][0]==28*N//100)
    count=0
    for (a0,v0),(a1,v1) in zip(data,data[1:]):
        n=verify(a0,a1,v0,v1,True)
        check(n>0)
        count+=n
    print("Distance 15-20 percent, parameter intervals",len(data)-1,"spatial leaves",count)
if __name__=="__main__":
    allchecks(json.loads(Path(__file__).with_name('near9mix_table.json').read_text()))
    print("Ninth moment low correlation band verified.")


