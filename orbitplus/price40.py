"""Independent joint density/energy/correlation price check for Protocol40, modes 0 and 2."""
from fractions import Fraction as Q
from pathlib import Path
import sys,json
from math import ceil
S=10**9
C=tuple(Q(j,40) for j in range(5,17))
def need(s,k):
    if not s:
        raise ArithmeticError(k)

def bern(y):
    a,b,c,d=y
    u=27*b-8*a-d
    v=27*c-a-8*d
    return (a,(2*u-v)/18,(2*v-u)/18,d)

def check(row):
    u,v,x,y,d0,L,U,mode,p,q=row
    need(all(type(i) is int for i in [*row[:8],*p,*q]),"raw types")
    need(250<=u<v<=300 and 4000<=x<y<=9500 and 250<=d0<=500 and 0==L<U<=750 and mode in (0,2),row[:8])
    for z in (p,q):
        need(len(z)==115 and max(map(abs,z))<=200*S,"length/size")
        need(min(z[11:31]+z[42:62]+[z[85]]+z[88:100])>=0 and min(z[12],z[43])>=1000000 and z[87]==0,"signs")
    d0,u,v,U=(Q(i,1000) for i in (d0,u,v,U))
    O=U-(1-2*v)**2
    need(0<O<=1,O)
    if mode==2:
        need(O<=Q(27,50) and (1-2*u)**2<=Q(1,5),"mode2")
        a1,b1=-Q(17,10),Q(29,100)
    else:
        a1=b1=0
    def value(i,j,bottom):
        d=((3-j)*u+j*v)/3
        a=Q((3-i)*x+i*y,30000)
        z=[Q((3-i)*c+i*b,3) for c,b in zip(p,q)]
        h=d0-d
        W=0 if bottom else U-(1-2*d)**2
        cost=0
        for off in [0,31]:
            B=z[off:off+31]
            cost+=B[0]+(B[1]+B[2])*d+(B[3]+B[4])*d*d
            cost+=h*B[5]+d*h*(B[6]+B[7])+h*h*B[12]
            cost+=d*(1-d)*B[10]+d*(B[11]+B[13])/2+d*d*B[14]
        cost+=d*d*(z[63]+z[65]+2*z[64])+2*d*h*(z[68]+z[69])
        cost+=W*h*(2*(z[81]+z[82])-(1-a*a)*(z[79]+z[80]))
        cost+=W*z[86]+3*z[85]*O*O+sum((a1*W+b1)*c*c*h for c,h in zip(C,z[88:100]))
        return cost
    bounds=[]
    for bottom in [True,False]:
        mat=[bern([value(i,j,bottom) for i in range(4)]) for j in range(4)]
        for col in zip(*mat):
            bounds.extend(bern(col))
    bound=-ceil(max(bounds))
    price=128*((1+Q(x,10000))/2)**9*bound/S
    need(price>=Q(1,1000),(row[:8],price))
    return bound,price
if __name__=="__main__":
    files=list(map(Path,sys.argv[1:])) or [Path(__file__).with_name("suite_trial.json")]
    for p in files:
        rows=json.loads(p.read_text(encoding="utf-8-sig"))
        results=[check(row) for row in rows]
        print("PASS",p.name,len(rows),"price minimum",min(u[1] for u in results),flush=True)
