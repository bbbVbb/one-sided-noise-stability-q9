"""Read-only cross-checks of verify50.py in the original R4 directory layout."""
from BandCheck import src,price,check,S,F,comb,json
from math import ceil,floor
import verify50 as v
CUTS=[F(c,1000) for c in range(125,301,25)]
CAP=F(44,100)
def cubic(y):
    y0,y1,y2,y3=y
    A=27*y1-8*y0-y3
    B=27*y2-y0-8*y3
    return [y0,(2*A-B)/18,(2*B-A)/18,y3]
def price_max(row):
    l,h,x,y,g,p,q=row
    ref=F(g,1000)
    prices=[]
    for use_cap in (False,True):
        curves=[]
        for i in range(4):
            t=F(i,3)
            a=(x+t*(y-x))/10000
            z=[u+t*(v-u) for u,v in zip(p,q)]
            values=[]
            for j in range(4):
                d=(l+F(j,3)*(h-l))/1000
                W=F(69,100)-(1-2*d)**2 if use_cap else F(0)
                check(0<=W<=CAP)
                Z=z[86]+(d-ref)*((1-a*a)*(z[79]+z[80])-2*(z[81]+z[82]))
                values.append(price(z,ref,d)+W*Z)
            curves.append(cubic(values))
        prices.extend(c for seq in zip(*curves) for c in cubic(seq))
    check(len(prices)==32 and all(type(k)==F for k in prices))
    # Check all 32 controls before maximization by tracing the homogeneous products.
    calls=[]
    original=v.core.mul
    def traced(*args):
        result=original(*args)
        calls.append(tuple(result))
        return result
    try:
        v.core.mul=traced
        got=v.margin(p,q,x,y,ref,F(l,1000),F(h,1000))
    finally:
        v.core.mul=original
    check(len(calls)==15)
    for i in range(4):
        L=calls[3+3*i]
        GZ=calls[5+3*i]
        for j in range(4):
            check(prices[i+4*j]==L[j]/comb(3,j))
            check(prices[16+i+4*j]==(L[j]+GZ[j])/comb(3,j))
    check(got==-ceil(max(prices)))
    return got
def psd(z,a,n):
    ak=a**n
    t=(n-1)*ak
    def quad(u,b):
        ans=0
        for o,k in [(0,u),(31,b)]:
            X=ak*k;J=t*k
            ans+=k*k*(z[o+10]+(z[o+11] if n==1 else 0)+(n%2)*z[o+13]-F(-82,100)**n*z[o+14])
            ans-=z[o+3]*X*k+z[o+4]*X*X+z[o+6]*k*J+z[o+7]*X*J+z[o+8]*n*X*X+z[o+12]*J*J
        ans-=u*b*(z[63]*ak*ak+2*z[64]*ak+z[65]+2*z[68]*ak*t+2*z[69]*t)
        if n==1:
            L=u-b
            ans-=L*(z[72]*u+z[73]*b+z[74]*u*a+z[75]*b*a)
            ans-=(z[78]-z[86])*L*L
            for c,vv in zip(CUTS,z[88:]):
                ans-=vv*6*c*c*CAP*CAP*L*L
        if n==3:
            for vv in z[88:]:
                ans-=vv*(u-b)**2
        return ans
    A=quad(1,0);B=quad(0,1);C=quad(1,1)-A-B
    check(A>=0 and B>=0 and 4*A*B>=C*C,'PSD',a,n)
def interpolate(values):
    # Exact inversion of Bernstein evaluation at j/14 via forward differences.
    m=len(values)-1
    target=[0]*(m+1)
    factors=[F(1)]
    for i in range(m+1):
        for j,t in enumerate(factors):
            target[j]+=t*values[0]
        values=[s-r for r,s in zip(values,values[1:])]
        factors=[(m*r-i*s)/(i+1) for r,s in zip([F(0)]+factors,factors+[F(0)])]
    return [sum(c*F(comb(i,j),comb(m,j)) for j,c in enumerate(target[:i+1])) for i in range(m+1)]
def check_point(row):
    l,h,x,y,g,p,q=row;ref=F(g,1000)
    # Intercept the adapter in this one process only, before spatial subdivision.
    orig=v.core.spatial
    try:
        v.core.spatial=v.core.tailparams
        T=v.space(x,y,tuple(p),tuple(q),ref)
    finally:
        v.core.spatial=orig
    samples=[]
    for i in range(15):
        t=F(i,14)
        a=(x+t*(y-x))/10000
        B=(1-a*a)*((1+a)**9+(1-a)**9)
        z=[(r+t*(s-r))/S for r,s in zip(p[71:],q[71:])]
        samples.append((a,B,z))
    div=interpolate([B for a,B,z in samples])
    check(min(div)>0)
    for k,b in [(0,0),(0,1),(1,0),(1,1)]:
        values=[]
        for a,B,z in samples:
            beta=sum(2*c*f for c,f in zip(CUTS,z[17:]))
            r=a*a;s=1-r
            target=[z[0]+k*z[1]+b*z[2],z[3],z[4],z[7]-(k*r+s*ref)*z[8]-(b*r+s*ref)*z[9]+ref*(z[10]+z[11]),
                    z[8]-z[10],z[9]-z[11],z[12]-(k-b)*(a**3*z[13]+beta),z[13],-z[13],beta-a*s*z[13],
                    z[5],z[6],z[10],z[11]]
            values.append([B*y for y in target])
        for idx,pts in enumerate(zip(*values)):
            coeff=interpolate(pts)
            expected=[floor(v.core.W*c/g) for c,g in zip(coeff,div)]
            check(expected==T[k][b][0,idx,:,0,0].tolist(),'tail floor',x,y,k,b,idx)
def main():
    data=json.loads((src/'table50.json').read_text())
    edge=4200
    budgets=[]
    count=0
    check(v.PS==CUTS and v.CAP==CAP and v.WT==S and v.AT==10000 and len(data)==33)
    for row in data:
        l,h,x,y,g,p,q=row
        check(l==225 and h==250 and x==edge and x<y and g in (243,250))
        edge=y
        for z in (p,q):
            check(len(z)==96 and all(type(k) is int and abs(k)<=200*S for k in z))
            check(abs(z[78]-z[86])<=200*S and z[85]==z[87]==0 and min(z[88:])>=0)
            for o in [0,31]:
                check(min(z[o+11:o+31])>=0 and z[o+12]>=10**6)
        M=price_max(row)
        check(M==v.margin(p,q,x,y,F(g,1000),F(l,1000),F(h,1000)),'margin',x,y)
        budget=M*128*F(x+10000,20000)**9/S
        check(budget>=F(1,1000),'threshold',x,y)
        budgets.append((budget,x,y))
        orig=(v.core.CAP,v.core.PS)
        check(v.spec(x,y,tuple(p),tuple(q))[0]==0,'spec',x,y)
        check((v.core.CAP,v.core.PS)==orig and v.core.spec.cache_info().currsize==0)
        check_point(row)
        for t in [F(0),F(1,5),F(1,2),F(3,4),F(1)]:
            a=(x+t*(y-x))/10000
            z=[r+t*(s-r) for r,s in zip(p,q)]
            for n in [1,2,3,4,5,7,11,29,71,101,251]:
                psd(z,a,n)
                count+=1
    check(edge==8000)
    m,x,y=min(budgets)
    print('PASS boxes',len(data),'price controls',32*len(data),'tail floors',4*14*15*len(data),'PSD samples',count)
    print('lowest normalized D budget at',x,y,'equals',m,'approx',float(m))
if __name__=='__main__':main()

