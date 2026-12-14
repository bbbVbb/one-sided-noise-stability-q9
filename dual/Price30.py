"""Independent price controls by tensor interpolation. Not needed by the official proof run."""
from math import comb,ceil
from fractions import Fraction as Q
from pathlib import Path
import sys,json
where=Path(__file__).resolve().parent
sys.path.insert(0,str(where.parent/'nearjoint'))
import verify40
def need(c,*args):
    if not c:raise ValueError(args)
def cubic(values):
    b,s,t,e=values
    A=27*s-8*b-e;B=27*t-b-8*e
    return (b,(2*A-B)/18,(2*B-A)/18,e)
def one(row):
    l,h,x,y,anchor,L,H,mode,z,v=row
    low,high,d0,minimum,maximum=(Q(i,1000) for i in (l,h,anchor,L,H))
    u=minimum-(1-2*low)**2
    b=maximum-(1-2*high)**2
    m2=(1-2*low)**2
    C=max(3*u,9*u-6*m2)
    alp=6*(u*u+u*b+b*b)-3*C*(u+b)
    bet=6*u**3-3*C*u*u-alp*u+max(0,3*C-18*u)*(b-u)**2/4
    need(mode==1 and 0<u<b<1)
    need((b,C,alp,bet)==verify40.constants(low,high,minimum,maximum,mode))
    controls=[]
    for mass in (minimum,maximum):
        values=[]
        for i in range(4):
            a=Q((3-i)*x+i*y,30000)
            c=[Q(r*(3-i)+s*i,3) for r,s in zip(z,v)]
            price=[]
            for j in range(4):
                d=Q(l*(3-j)+h*j,3000)
                W=mass-(1-2*d)**2
                t=d0-d
                cost=0
                for offset in (0,31):
                    val=[1,d,d,d*d,d*d,t,t*d,t*d,0,0,d*(1-d),d/2,t*t,d/2,d*d]
                    cost+=sum(m*c[offset+j] for j,m in enumerate(val))
                cost+=(c[63]+2*c[64]+c[65])*d*d+2*(c[68]+c[69])*t*d
                cost+=3*b*b*c[85]
                cost+=sum(c[k]*Q(k-83,40)**2*(alp*W+bet) for k in range(88,100))
                cost+=W*(c[86]-t*((1-a*a)*(c[79]+c[80])-2*(c[81]+c[82])))
                price.append(cost)
            values.append(cubic(price))
        controls.extend(t for q in zip(*values) for t in cubic(q))
    need(len(controls)==32)
    budget=-ceil(max(controls))
    calls=[]
    original=verify40.mul
    def traced(*args):
        result=original(*args)
        calls.append(tuple(result))
        return result
    try:
        verify40.mul=traced
        need(budget==verify40.margin(z,v,x,y,d0,low,high,minimum,maximum,mode),row[:8])
    finally:
        verify40.mul=original
    need(len(calls)==23)
    for i in range(4):
        base=calls[3+5*i]
        for k in range(2):
            cost=calls[5+5*i+2*k]
            for j in range(4):
                need(controls[16*k+4*j+i]==(base[j]+cost[j])/comb(3,j),row[:8],i,j,k)
    floor=Q(128*budget,10**9)*Q(x+10000,20000)**9
    need(floor>=Q(1,1000))
    return floor, row[:8]
if __name__=='__main__':
    rows=json.loads((where/'Table30High.json').read_text())
    m,box=min(map(one,rows))
    print('PASS',len(rows),'rows,',32*len(rows),'controls. Smallest guaranteed D price floor',m,'at',box,'approx',float(m))

