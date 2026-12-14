"""Incremental independent spectral and price verification for protocol-40 rows."""
from pathlib import Path
from collections import Counter
import sys,hashlib,json,time
from fractions import Fraction as Q
from math import ceil
from price40 import need,C,bern
import block_alt as spec

root=Path(__file__).resolve().parent.parent
A=root/'rev9'/'m30'
B=root/'dual'
P=root/'rev9'/'band40'
def cub(row):
    u,v,x,y,d,L,U,mode,p,q=row
    M=(1-Q(2*u,1000))**2
    a=Q(L,1000)-M
    b=Q(U,1000)-(1-Q(2*v,1000))**2
    need(0<b<=1,row[:8])
    if mode==0:return 2*b,0,0
    need(mode==1 and 0<a<b,row[:8])
    c=9*a-6*min(M,a)
    # F(b)-F(a) divided by b-a by direct polynomial division.
    slope=6*(a*a+a*b+b*b)-3*c*(a+b)
    bias=3*a*b*(c-2*(a+b))+max(0,3*(c-6*a))*(a-b)**2/4
    return c,slope,bias

def price(row):
    u,v,x,y,d,L,U,mode,p,q=row
    need(all(type(i) is int for i in [*row[:8],*p,*q]),"raw types")
    need(250<=u<v<=350 and 4200<=x<y<=9450 and 250<=d<=500 and 0<=L<U<=750 and mode in (0,1),row[:8])
    for z in (p,q):
        need(len(z)==115 and max(map(abs,z))<=2*10**11,"length/size")
        need(min(z[11:31]+z[42:62]+[z[85]]+z[88:100])>=0 and min(z[12],z[43])>=1000000 and z[87]==0,"signs")
    if mode==1:need(1000*L>(1000-2*u)**2,"strictly positive W")
    else:need(L==0,"mode0")
    c,alpha,beta=cub(row)
    R=Q(U,1000)-(1-Q(2*v,1000))**2
    def value(i,j,limit):
        t=Q((3-j)*u+j*v,3000)
        a=Q((3-i)*x+i*y,30000)
        z=[Q((3-i)*e+i*b,3) for e,b in zip(p,q)]
        h=Q(d,1000)-t
        W=Q(limit,1000)-(1-2*t)**2 if limit else 0
        cost=0
        for off in (0,31):
            T=z[off:off+31]
            cost+=T[0]+(T[1]+T[2])*t+(T[3]+T[4])*t*t
            cost+=h*T[5]+t*h*(T[6]+T[7])+h*h*T[12]
            cost+=t*(1-t)*T[10]+t*(T[11]+T[13])/2+t*t*T[14]
        cost+=t*t*(z[63]+z[65]+2*z[64])+2*t*h*(z[68]+z[69])
        cost+=W*h*(2*(z[81]+z[82])-(1-a*a)*(z[79]+z[80]))
        cost+=W*z[86]+3*z[85]*R*R+sum((alpha*W+beta)*e*e*r for e,r in zip(C,z[88:100]))
        return cost
    bounds=[]
    for s in (L,U):
        mat=[bern([value(i,j,s) for i in range(4)]) for j in range(4)]
        for col in zip(*mat):bounds.extend(bern(col))
    bound=-ceil(max(bounds))
    price=128*((1+Q(x,10000))/2)**9*bound/10**9
    return bound,price

def tag(row):
    return hashlib.sha256(json.dumps(row,separators=(',',':')).encode('ascii')).hexdigest()

def tables(names):
    out=[]
    for name in names:
        if name=='low':files=list((A/'cert').glob('B*.json'))
        elif name=='high':files=list((B/'small').glob('row_*.json'))
        else:files=[Path(name)]
        for p in sorted(files):
            t=json.loads(p.read_text(encoding='utf-8-sig'))
            if isinstance(t[0],int):out.append(t)
            else:out.extend(t)
    return out

def loop(f,kind):
    log=Path(__file__).with_name('checks30_'+kind+'.jsonl')
    done={}
    if log.exists():
        for line in log.read_text(encoding='ascii').splitlines():
            k,ok,sig,z,tm=json.loads(line)
            if ok:done[k]=z
    rows=tables(sys.argv[1:] or ('low','high'))
    need(len(rows)>0,"No input rows")
    print('input',len(rows),'pending',sum(tag(r) not in done for r in rows),flush=True)
    c=0
    for r in rows:
        key=tag(r)
        if key in done:continue
        start=time.time()
        try:
            z=f(r)
            need(z,(kind,r[:8]))
            ok=True
        except Exception as e:
            ok=False
            z=repr(e)
        with log.open('a',encoding='ascii') as file:
            file.write(json.dumps((key,ok,r[:8],z,round(time.time()-start,3)))+'\n')
        if ok:done[key]=z
        else:print("FAIL",r[:8],z,flush=True)
        c+=1
        if c%20==0:print("processed",c,flush=True)
    need(all(tag(r) in done for r in rows),"incomplete checks")
    print('PASS',kind,len(rows),flush=True)

if __name__=='__main__':
    raise SystemExit("Run python -B summary30.py mid high whole")

