"""Additional distance range 0.12 through 0.15 for the ninth moment."""
from near9 import (N,W,E,Q,check,prod,sp,cover,halves,atanh2,positive_1d,
                   lcm,factorial,comb,lru_cache,Path,json)
def eneg(z):
    # upper bound on E*exp(-z/E)
    check(z>=0)
    part=tot=E
    for j in range(1,80):
        part=part*z//(E*j)
        tot+=part
    return (E*E+tot-1)//tot

@lru_cache(None)
def price(d,a):
    # E*[delta+(1-delta)*exp(-10r)]^(1/r), upper
    hi=eneg(10*a*a*E//(N*N))
    q=Q(d*E+(100-d)*hi,100*E)
    check(Q(0)<q<=1)
    L=Q(0)
    while q<Q(1,2):
        q*=2
        L+=atanh2(Q(1,3))
    L+=atanh2((1-q)/(1+q))
    return eneg(int(L*E*N*N/(a*a)))

@lru_cache(None)
def lower(j):
    # degree-9 Taylor lower bound on exp(10(K-1)), on K in [j/8,(j+1)/8]
    t=Q(10*(8-j),8)
    check(0<t<=10)
    v=sum(t**i/factorial(i) for i in range(45))+t**44/factorial(44)
    return [int(E*sum(Q(10,8)**b*comb(i,b)/(comb(9,b)*factorial(b)) for b in range(i+1))/v) for i in range(10)]

def octaves(rows):
    parts=[rows]
    for _ in range(3):
        more=[]
        for last in parts:
            left,right=zip(*(halves(r) for r in zip(*last)))
            more.extend((list(zip(*left)),list(zip(*right))))
        parts=more
    return parts

@lru_cache(None)
def rootcost(d,a):
    # lower bound on E*delta^(1/(3-2r))
    y=Q(d,100)
    L=Q(0)
    while y<Q(1,2):
        y*=2
        L+=atanh2(Q(1,3))+Q(1,10**17)
    check(Q(1,2)<=y<1 and Q(2,3**37)/(37*(1-Q(1,9)))<Q(1,10**17))
    L+=atanh2((1-y)/(1+y))+Q(1,10**17)
    t=L*N*N/(3*N*N-2*a*a)
    check(0<t<3)
    # lower Taylor approximation of exp(-t), order 25
    return int(E*sum((-t)**j/factorial(j) for j in range(26)))

@lru_cache(None)
def rootupper(j,n):
    # H in [j/2^n,(j+1)/2^n], upper tangent at h=(2j+1)/2^(n+1)
    u=2*j+1
    lo=0;hi=E
    while hi-lo>1:
        m=(hi+lo)//2
        if (m**3<<(n+1))>=E**3*u:hi=m
        else:lo=m
    v=hi
    check((v**3<<(n+1))>=E**3*u)
    den=27*u
    return tuple((v*(18*u+2*(9*j+i))+den-1)//den for i in range(10))

def revcover(rows,y,j=0,n=0,depth=0):
    if not y:
        return cover(rows)
    tax=[y*u for u in rootupper(j,n)]
    if all(all(v>=t for v,t in zip(row,tax)) for row in rows):
        return 1
    if depth>=43:return 0
    if n<3 or (j<=1 and n<11) or depth%2==0:
        # columns are H
        left,right=zip(*(halves(row) for row in rows))
        a=revcover(left,y<<9,2*j,n+1,depth+1)
        if not a:return 0
        b=revcover(right,y<<9,2*j+1,n+1,depth+1)
    else:
        left,right=zip(*(halves(row) for row in zip(*rows)))
        a=revcover(list(zip(*left)),y<<9,j,n,depth+1)
        if not a:return 0
        b=revcover(list(zip(*right)),y<<9,j,n,depth+1)
    return a+b if b else 0

def spatial(F,z,A,R):
    # z = alpha, k, l, K, H, kH-lK, uK,uH, v, w, y
    # A, R give the same controls multiplied by a and r before conversion.
    # Overall extra scale 4 * 252^2
    w=4*252**2*z[9]; y=4*252**2*z[10]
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
        if w==0:
            yield [[val*E for val in row] for row in rows],y
        else:
            for j,part in enumerate(octaves(rows)):
                yield [[val*E+(w*lower(j)[i]<<27) for val in row] for i,row in enumerate(part)],y<<27

def price_check(d,left,right,base,plus,minus,depth=0):
    end=(right+(1<<depth)-1)>>depth
    P=price(d,end)
    R=rootcost(d,end)
    if all(b*E+x*P-y*R<=0 for b,x,y in zip(base,plus,minus)):
        return True
    if depth>=16:return False
    a,b=halves(base)
    c,e=halves(plus)
    f,g=halves(minus)
    return (price_check(d,2*left,left+right,a,c,f,depth+1)
        and price_check(d,left+right,2*right,b,e,g,depth+1))

def verify(a0,a1,v0,v1,verbose=False):
    check(type(a0) is int and type(a1) is int and 19*N//100<=a0<a1<=N)
    for v in (v0,v1):
        check(len(v)==11 and all(type(x) is int for x in v))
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
    bases={12:[],15:[]};plus=[];minus=[]
    for i in range(10):
        z=[v[i]*N**9 for v in lin]
        A=[v[i]*N**8 for v in aU]; R=[v[i]*N**7 for v in a2U]
        D=[v[i]*N**6 for v in a3U]
        # after multiplication by 1000
        L0=1000*(sum(z[1:5])+margin[i]*(W//100)*N**8)+412*sum(R[j]-D[j] for j in (6,7))
        L1=1000*sum(z[j]-R[j] for j in (6,7))+250*(z[8]-A[8])
        norm=252//comb(9,i)
        for d in (12,15):
            bases[d].append(norm*(10000000*z[0]+100*d*L0+d*d*L1))
        plus.append(norm*10000000*z[9])
        minus.append(norm*10000000*z[10])
        results.append((F[i],z,A,R))
    for d in (12,15):
        if not price_check(d,a0,a1,bases[d],plus,minus):
            if verbose:print("price fail",a0,a1,d)
            return 0
    count=0
    for i,x in enumerate(results):
        for bc,(rows,y) in enumerate(spatial(*x)):
            n=revcover(rows,y)
            if not n:
                if verbose:print("point fail",a0,a1,i,bc)
                return 0
            count+=n
    return count

def allchecks(data):
    check(data[0][0]==19*N//100 and data[-1][0]==N)
    count=0
    for (a0,v0),(a1,v1) in zip(data,data[1:]):
        n=verify(a0,a1,v0,v1,True)
        check(n>0)
        count+=n
    print("Distance 12-15 percent, parameter intervals",len(data)-1,"spatial leaves",count)
if __name__=="__main__":
    from near9 import level
    level()
    allchecks(json.loads(Path(__file__).with_name('near9plus_table.json').read_text()))
    print("Ninth moment extension verified.")

