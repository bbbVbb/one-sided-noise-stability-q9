"""One-process/non-spectral audit of nearjoint/table40.json.
Use python -B Projection40Check.py [--rerun] from any directory.
No optimisation (-O).  See Projection40Review.md.
"""
import os,sys,json,hashlib,itertools
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
from fractions import Fraction as Q
from math import comb,lcm,ceil,floor
from pathlib import Path
from functools import lru_cache
path=Path(__file__).resolve().parents[1]/'nearjoint'
sys.path.insert(0,str(path))
import verify40 as code
if not __debug__:raise ValueError('disable -O')
I=10**9
@lru_cache(None)
def matrix(n):
    # inverse sample-to-Bernstein transform, not homogeneous convolution
    A=[]
    for i in range(n+1):
        x=Q(i,n)
        A.append([comb(n,j)*x**j*(1-x)**(n-j) for j in range(n+1)]+[Q(j==i) for j in range(n+1)])
    for i in range(n+1):
        A[i]=[x/A[i][i] for x in A[i]]
        for j in range(n+1):
            if i!=j:A[j]=[x-A[j][i]*y for x,y in zip(A[j],A[i])]
    d=lcm(*(x.denominator for r in A for x in r[n+1:]))
    return d,[[int(d*x) for x in r[n+1:]] for r in A]

def B(v):
    d,A=matrix(len(v)-1)
    e=lcm(*(x.denominator for x in v))
    z=[int(x*e) for x in v]
    return [Q(sum(x*y for x,y in zip(r,z)),d*e) for r in A]

def cube():
    a,b=Q(1,5),Q(1,3)
    least=1
    for x,y in zip((0,a,b),(a,b,Q('.54'))):
        vals=[]
        for i in range(4):
            W=x+Q(i,3)*(y-x)
            z=min(W,a)
            P=Q('.29')-Q('1.7')*W-6*W**3+Q('5.4')*W**2-max(0,Q('3.6')-18*W+12*z)*z*W
            vals.append(P)
        v=B(vals)
        least=min(least,min(v))
        print('cubic controls',x,y,*v)
    assert least==Q('.001856')

def lines(v,w,u):
    return [p+(q-p)*u for p,q in zip(v,w)]
def price(z,d,a,W,d0,cap,alpha,beta):
    E=0
    for i in (0,31):
        v=z[i:]
        E+=v[0]+(v[1]+v[2])*d+(v[3]+v[4])*d**2
        E+=(d0-d)*(v[5]+d*(v[6]+v[7]))+(d0-d)**2*v[12]
        E+=d*(1-d)*v[10]+d*(v[11]+v[13])/2+d**2*v[14]
    E+=(z[63]+2*z[64]+z[65])*d**2+2*d*(d0-d)*(z[68]+z[69])
    E+=W*((d-d0)*((1-a*a)*(z[79]+z[80])-2*(z[81]+z[82]))+z[86])
    E+=3*z[85]*cap**2
    for j in range(88,100):E+=z[j]*Q(j-83,40)**2*(alpha*W+beta)
    return E

def margin(l,h,x,y,d0,v,w,cap,alpha,beta):
    worst=None
    for upper in (0,1):
        raw=[]
        for i in range(4):
            u=Q(i,3)
            z=lines(v,w,u)
            a=Q(x+(y-x)*u,10**4)
            dp=[l+(h-l)*Q(j,3) for j in range(4)]
            raw.append(B([price(z,d,a,upper*(Q('.70')-(1-2*d)**2),d0,cap,alpha,beta) for d in dp]))
        m=max(max(B(v)) for v in zip(*raw))
        if worst is None or m>worst:worst=m
    return -ceil(worst)
def mon(*x):return ''.join(sorted(x))
basis=('','K','H','KK','HK','HH','L','KL','HL','LL','KLL','HLL','LLL','X','KX','HX','Y','KY','HY','LX','LY')
assert all(t==mon(*t) for t in basis)
pairs=((0,1),(0,2),(1,1),(1,2))
def terms(k,l,a,z,d,C):
    # Strip one common L. X,Y denote J_K,J_H.
    E=dict.fromkeys(basis,Q(0))
    def add(index,r,*pairs):
        for t,c in pairs:E[mon(*t)]+=r*c*z[index]
    for i,(m,c) in enumerate(zip(('', '', '', 'K','H','X','Y','L'),(1,k,l,1,1,1,1,1))):
        add(71+i,1,(m,c))
    for i,(b,x,j) in enumerate(((k,'K','X'),(l,'H','Y'))):
        add(79+i,1,('L'+x,1),('L',-a*a*b-(1-a*a)*d))
        add(81+i,1,('L'+j,1),('L'+x,-1),('L',d))
    add(83,1,('LL',1))
    add(84,1,('LLK',1),('LLH',-1),('LL',-a**3*(k-l)),('LLL',-a*(1-a*a)))
    add(85,1,('LLL',1))
    for idx in range(88,100):
        c=Q(idx-83,40)
        add(idx,1,('LLL',2*c-C*c**2),('LL',-2*c*(k-l)))
    forms=(({ '':k-d},{'':l-d}),({'K':1,'':-d},{'H':1,'':-d}),({'X':1},{'Y':1}))
    def t(n):return 1,a**n,(n-1)*a**n
    id=100
    for u,v in pairs:
        for i,j in itertools.product(range(2),repeat=2):
            if u==v and i>j:continue
            for p,cp in forms[u][i].items():
                for q,cq in forms[v][j].items():add(id,cp*cq,(p+q,1))
            # form H_1 literally from the two elementary matrices
            H=[[Q(0),Q(0)],[Q(0),Q(0)]]
            H[i][j]+=t(1)[u]*t(2)[v]
            H[j][i]+=t(1)[v]*t(2)[u]
            sD=sum((H[0][r]-H[1][r])*(b-d) for r,b in enumerate((k,l)))/2
            add(id,1,('L',-sD))
            id+=1
    assert id==115
    return [E[t] for t in basis]
def top(a,u,z):
    # Return numerator of -F + lambda W, removing the constant d0 terms.
    p,q=1-a,1+a
    b=[comb(9,j)*(p**j*q**(9-j)+q**j*p**(9-j)) for j in range(10)]
    db=[comb(9,j)*(p**j*q**(9-j)*((9-j)/q-j/p)+q**j*p**(9-j)*(j/q-(9-j)/p)) for j in range(10)]
    t=1-a*a; lam=z[66]/I
    den=t*b[0]
    F=[t*(lam*(r+a*r1/9)-r) for r,r1 in zip(b,db)]
    K=[t*lam*r*(j+1)/9 for j,r in enumerate(b[1:])]
    H=[-t*lam*r*(9-j)/9 for j,r in enumerate(b[:-1])]
    c=den-t*lam*a*db[0]/9
    l=(1-u,u)
    return den,F+K+H+[c]+[den*j for j in l]+[a*a*b[0]*j*k for j in l for k in l]
def spatialcoeffs(x,y,d,v,w,C):
    inputs=[]
    for i in range(15):
        u=Q(i,14)
        a=Q(x+(y-x)*u,10000);z=lines(v,w,u)
        den,raw=top(a,u,z)
        inputs.append((a,z,den,raw))
    D=B([den for a,z,den,raw in inputs])
    assert min(D)>0
    F=code.blend(x,y,v,w)
    topref=[r+s+t+[j]+k+l for r,s,t,j,k,l in F]
    for j,series in enumerate(zip(*(e[-1] for e in inputs))):
        for i,num in enumerate(B(series)):assert num==D[i]*topref[i][j],('top',i,j)
    tail=code.tailparams(x,y,v,w,d,C)
    for k,l in itertools.product((0,1),repeat=2):
        sample=[[t*den for t in terms(k,l,a,z,d,C)] for a,z,den,_ in inputs]
        for j,series in enumerate(zip(*sample)):
            for i,num in enumerate(B(series)):
                expected=floor(2**23*num/(D[i]*I))
                got=int(tail[k][l][0,j,i,0,0])
                assert got==expected,('tail',k,l,j,i,expected,got)

def check(row):
    lo,hi,x,y,g,L,U,m,v,w=row
    assert all(type(n)==int for n in (lo,hi,x,y,g,L,U,m,*v,*w))
    assert 250<=lo<hi<=300 and 4200<=x<y<=8000 and (L,U)==(0,700)
    assert 250<=g<=300 and m in (0,2)
    for z in (v,w):
        assert len(z)==115 and z[85]>=0 and z[87]==0 and min(z[88:100])>=0
        assert max(map(abs,z))<=200*I
        for i in (0,31):assert min(z[i+11:i+31])>=0 and z[i+12]>=10**6
    l,h,d=[Q(n,1000) for n in (lo,hi,g)]
    cap=Q('.7')-(1-2*h)**2
    assert 0<cap<=Q('.54')
    if m==2:
        assert (1-2*l)**2<=Q('.2')
        C,alpha,beta=Q('1.8'),Q('-1.7'),Q('.29')
    else:C,alpha,beta=2*cap,0,0
    assert (cap,C,alpha,beta)==code.constants(l,h,0,Q('.7'),m)
    r=margin(l,h,x,y,d,v,w,cap,alpha,beta)
    assert r==code.margin(v,w,x,y,d,l,h,0,Q('.7'),m)
    D=128*Q(10000+x,20000)**9*r/I
    assert D>=Q('.001')
    spatialcoeffs(x,y,d,v,w,C)
    count=0
    if '--rerun' in sys.argv:
        ok,count=code.spatial(x,y,tuple(v),tuple(w),d,C)
        assert ok
    return D,count
def cover(rows):
    sections=[]
    for a,b in ((0,(250,300)),(2,(4200,8000))):
        pts=sorted(set([*b]+[x for r in rows for x in r[a:a+2]]))
        assert (pts[0],pts[-1])==b
        sections.append(list(zip(pts,pts[1:])))
    hits=[]
    for (l,h),(x,y) in itertools.product(*sections):
        n=sum(r[0]<=l<h<=r[1] and r[2]<=x<y<=r[3] for r in rows)
        assert n>0,(l,h,x,y)
        hits.append(n)
    print('elementary tiles',len(hits),'min/max multiplicity',min(hits),max(hits))
def run():
    for f in ('table40.json','verify40.py','verify55.py','Adjacent40.md'):
        print(f,hashlib.sha256((path/f).read_bytes()).hexdigest())
    cube()
    rows=json.loads((path/'table40.json').read_bytes())
    cover(rows)
    vals=[];tot=0
    for row in rows:
        D,n=check(row)
        vals.append((D,row[:8]));tot+=n
        print(*row[:8],float(D),n,flush=True)
    print('min',min(vals),float(min(vals)[0]))
    print('n0 n2',sum(r[7]==0 for r in rows),sum(r[7]==2 for r in rows))
    print('PASS',len(rows),'rows',tot,'spatial leaves in this run')
if __name__=='__main__':run()

