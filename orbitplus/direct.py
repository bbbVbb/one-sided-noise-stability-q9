"""Independent trial-cap proof by leading integer determinants."""
from fractions import Fraction as F

Q=10**23

def ceil(a,b):
    return -((-a)//b)

def accepts(t,Vmax,cap):
    if type(Vmax) not in (int,F) or Vmax<0 or type(cap) not in (int,F):
        raise TypeError("rational parameters required")
    a=F(t["a"],t["unit"])
    p=t["multipliers"]
    scale=t["scale"]
    adj=[p.get("adj%d"%j,0) for j in range(7)]
    Vmax=min(F(1),F(Vmax))
    m=[[p.get("m%d%d"%(i,j),0) for j in range(6)] for i in range(4)]
    T=(2+a)/3
    B=(sum(abs(v) for row in m for v in row[1:])+sum(map(abs,adj)))*(3/(1-a))**2/scale
    K=max(4,ceil(150*a.denominator,a.denominator-a.numerator))
    while B*T**K>F(1,10**17):
        K+=max(4,K//5)
        if K>20000:
            raise ArithmeticError("tail too long")
    goal=(cap-F(1,10**17))*Q//1
    if max(row[0] for row in m)*Q>scale*goal:
        return False
    # T_k=c/d, T_{k+1}=ac/d. All entries below are integer estimates
    # in units Q^-1 on the diagonal and Q^-2 on the squared edges.
    n,b=a.numerator,a.denominator
    c,d=1,1
    s=b*b-n*n
    def diag(row,u,j,v,extra=0):
        z=(row[0]+extra)*v*v + row[1]*u*v + row[2]*j*v
        z+=row[3]*u*u+row[4]*u*j+row[5]*j*j
        return ceil(z*Q,v*v*scale)
    def edge(k):
        # k couples levels k and k+1.
        ve=b*b*b*d
        L,R=c*b**3,c*n*b*b
        U,W=s*(k-1)*c*b,s*k*c*n
        if k%2:
            L,R,U,W=R,L,W,U
        z=sum(i*j for i,j in zip(adj,(L*ve,R*ve,U*ve,W*ve,L*R,U*R,L*W)))
        return ceil((k+1)*Vmax.numerator*(Q*z)**2,4*Vmax.denominator*(scale*ve**2)**2)
    pm,p0=0,1
    prev=0
    for k in range(1,K+1):
        c*=n
        d*=b
        if diag(m[2+k%2],c*b*b,s*k*c,d*b*b)>goal:
            return False
        if k==1:
            continue
        add=p.get("hg0.2",0)+p.get("hg0.4",0) if k==3 else 0
        z=goal-diag(m[k%2],c*b*b,s*(k-1)*c,d*b*b,add)
        pm,p0=p0,z*p0-prev*pm
        if p0<=0:
            return False
        prev=edge(k) if k<K else 0
    return True
