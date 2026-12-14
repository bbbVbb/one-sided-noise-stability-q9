"""Integer and rational verifier for the ninth moment, d in [.15,.20], a in [.93,1]."""
from fractions import Fraction as Q
from math import comb, factorial, isqrt, lcm
from functools import lru_cache

table={
    930 : [339006, 180700, -97892901, 275962800, 1039814, 46967, 6778235, -220725587, 328609556, 32560573] ,
    935 : [304095, 149139, -96824244, 278469740, 1025764, 41347, 5951554, -223450659, 330012289, 32825246] ,
    940 : [267468, 117089, -95703978, 281080727, 1009719, 36178, 5223502, -226539799, 332207376, 33072059] ,
    945 : [231780, 90730, -94518318, 283682150, 994901, 31591, 4472406, -229140967, 333319299, 33385898] ,
    950 : [199203, 69357, -93345748, 286413631, 981160, 27310, 3807077, -232042041, 335061004, 33674513] ,
    955 : [164617, 52342, -91958319, 288866377, 968876, 23564, 3136422, -234423300, 335685110, 34034020] ,
    960 : [134746, 39037, -90633920, 291539585, 957558, 19719, 2527011, -236915468, 336468848, 34313047] ,
    965 : [107194, 28881, -89261290, 294234685, 947389, 15995, 1984875, -239563616, 337517025, 34520841] ,
    970 : [82565, 21342, -87862958, 296995056, 938318, 13278, 1489736, -241840096, 337894902, 34880618] ,
    975 : [60059, 15936, -86366308, 299684012, 930461, 10469, 1061100, -244252922, 338445865, 35107098] ,
    980 : [40891, 12219, -84824823, 302402662, 923719, 8129, 696035, -246531109, 338714986, 35330793] ,
    985 : [25847, 9498, -83327554, 305374629, 916845, 6470, 402472, -248586670, 338612375, 35648670] ,
    990 : [13782, 7871, -81669714, 308174751, 910835, 5121, 182543, -250476644, 338135694, 35898349] ,
    995 : [6593, 7207, -80025426, 311092211, 906692, 4289, 50239, -252467057, 337874612, 36128353] ,
    1000: [0,0,-77500000,312000000,900000,0,0,-252000000,335000000,35600000],
}
def check(ok,*why):
    if not ok:raise ArithmeticError(why)

def mul(u,v):
    p=[0]*(len(u)+len(v)-1)
    for i,x in enumerate(u):
        for j,y in enumerate(v):p[i+j]+=x*y
    return p

@lru_cache(None)
def lagrange(n):
    # n! (1+t)^n P(t/(1+t)) by values at j/n, j=0,...,n.
    L=[]
    for i in range(n+1):
        v=[comb(n,i)*(-1)**(n-i)]
        for j in range(n+1):
            if i!=j:v=mul(v,[-j,n-j])
        L.append(v)
    for k in range(n+1):
        for j in range(n+1):
            check(sum(L[i][j]*i**k for i in range(n+1))==factorial(n)*n**k*(comb(n-k,j-k) if j>=k else 0))
    return list(zip(*L))

def project(values):
    return [sum(x*y for x,y in zip(row,values)) for row in lagrange(len(values)-1)]

def positive(y,at,depth=0):
    if min(y)>=0:return 1
    check(depth<20,'depth',at,depth)
    n=len(y)-1
    lo=[(1<<(n-j))*sum(comb(n-i,j-i)*y[i] for i in range(j+1)) for j in range(n+1)]
    hi=[(1<<j)*sum(comb(i,j)*y[i] for i in range(j,n+1)) for j in range(n+1)]
    return positive(lo,at,depth+1)+positive(hi,at,depth+1)

def affine(a,b,i,n):
    v,w=table[a],table[b]
    return Q((n-i)*a+i*b,1000*n),[Q((n-i)*x+i*y,n*10**8) for x,y in zip(v,w)]

def spatial(a,b):
    leaves=0
    # degrees in a, K and sqrt(1+1023H) equal at most 8, 10, 18
    blocks=[[],[],[],[]]
    for i in range(9):
        u,c=affine(a,b,i,8)
        p=(1-u)/2;q=1-p;r=u*u;S=p**9+q**9
        for k in range(4):
            h=k%2
            m=10 if k<2 else 18
            alpha,beta,gamma,eta,zeta=c[0:5] if k<2 else c[5:10]
            check(eta>=0 and zeta>=0)
            values=[]
            for j in range(m+1):
                t=Q(j,m)
                if k<2:
                    x=t
                    F=(p+q*x)**9+(q+p*x)**9-S-x*(2-S)
                    z=-625*x*(1-x)/(26-25*x)
                else:
                    x=t*(2+31*t)/33
                    F=S*((1-x)**9-1+x)
                    z=31*(x-t)/32
                M=alpha*(1-h)+beta*h+gamma*(x-h)+eta*(x-h)*(x+h*(1-r))+zeta*z
                values.append((M-F)*((26-25*x) if k<2 else 1))
            blocks[k].append(values)
    for k,B in enumerate(blocks):
        D=lcm(*(y.denominator for row in B for y in row))
        B=[project([y.numerator*(D//y.denominator) for y in row]) for row in B]
        for i,y in enumerate(zip(*map(project,zip(*B)))):
            leaves+=positive(y,(a,b,k,i))
    return leaves

unit=1<<96
def power(y,u,up):
    # y in (0,1], u>0. Upper or lower outward rounding.
    check(0<y<=1 and u>0)
    y0=-((-y*unit)//1) if up else y*unit//1
    w=u*unit//1 if up else -((-u*unit)//1)
    v=unit
    for _ in range(w//unit):v=(v*y0+(unit-1)*up)//unit
    for i in range(95,-1,-1):
        y0=isqrt(y0*unit-up)+up
        if w>>i&1:v=(v*y0+(unit-1)*up)//unit
    check(0<v<=unit)
    return Q(v,unit)

@lru_cache(None)
def mean(side,d,z,up):
    high=26 if side=='K' else 1
    y=Q(1,26 if side=='K' else 32)
    if z==1:return high*(d+(1-d)*y)
    return high*power(d+(1-d)*power(y,1/z,up),z,up)

def price(a,b,d):
    a0,a1=Q(a,1000),Q(b,1000)
    ku,kv=1/(2*a0*a0-1),1/(2*a1*a1-1)
    hv=1/(2-a1*a1)
    hw=hv+Q(1,4096)
    Ku=mean('K',d,ku,True)
    Kv=mean('K',d,kv,True)
    Hv=mean('H',d,hv,False)
    Hw=mean('H',d,hw,True)
    v=[]
    for i in range(13):
        t,c=affine(a,b,i,12)
        p=(1-t)/2;q=1-p;r=t*t;S=p**9+q**9
        sk=2*r-1;sh=2-r
        check(sk>0 and sh>0)
        K=Kv+(Ku-Kv)*(1/sk-kv)/(ku-kv)
        H=Hv+(Hv-Hw)*(hv-1/sh)/(hw-hv)
        U=(1-r)*(d*d-d)+r*(1-t)*Q('.4285')*d
        B=(1-d)*(c[0]+c[5])+d*(c[1]+c[6])+U*(c[3]+c[8])
        B+=c[4]*(K-1-25*d)+c[9]*((1+31*d)/32-H)
        cost=2*(1-S)*d+B+(Q(1,250) if a<935 else Q(1,40) if a<940 else Q(1,16) if a<960 else Q(1,5))*(1-t)*d
        v.append(-sk*sh*cost)
    y=project(v)
    return positive(y,('mean',a,b,d))

def main(lo=930):
    idx=sorted(t for t in table if t>=lo)
    check(idx[0]==lo and idx[-1]==1000 and all(len(table[t])==10 for t in idx))
    total=means=0
    for a,b in zip(idx,idx[1:]):
        u=spatial(a,b)
        m=sum(price(a,b,d) for d in [Q('.15'),Q('.20')])
        total+=u;means+=m
        print('a*1000 =',a,b,'space',u,'mean',m)
    print('PASS',len(idx)-1,'segments,',total,'spatial leaves,',means,'mean leaves.')
if __name__=='__main__':main()

