"""Independent full families; exact budgets, new point coefficients, or original spatial replay."""
import sys,json
from fractions import Fraction as Q
from math import ceil
from check30 import root,A,B,P,price,cub,loop,need,spec
from tail40 import prod,rows,weights,rep,coords
sys.path.insert(0,str(P))
try:
    import Whole as direct
except ImportError:
    import Direct as direct

def formula(r):
    l,h,x,y,d0,lo,hi,mode,w,v=r
    bound,price_min=price(r)
    need(price_min>=Q(1,1000),('price',r[:8],price_min))
    d,l,h,lo,hi=[Q(z,1000) for z in [d0,l,h,lo,hi]]
    need(prod.margin(w,v,x,y,d,l,h,lo,hi,mode)==bound,"margin mismatch")
    constants=cub(r)
    need(prod.constants(l,h,lo,hi,mode)==(hi-(1-2*h)**2,*constants),"mode")
    C0=constants[0]
    out=prod.tailparams(x,y,w,v,d,C0)
    ct=0
    for k in [0,1]:
        for l0 in [0,1]:
            R=rows(d,C0,k,l0)
            A=[rep(t,R) for t in (w,v)]
            for j,(u,den) in enumerate(weights(x,y)):
                for z in range(len(coords)):
                    num=sum(c*u[b][i] for b in (0,1) for i,c in A[b][z].items())
                    got=int(out[k][l0][0,z,j,0,0])
                    expect=(2**23*num)//den
                    need(got==expect,(r[:8],k,l0,j,z,got,expect))
                    ct+=1
    return [bound,str(price_min),ct]

def short(r):
    l,h,x,y,d,w,v=r
    need(250<=l<h<=350 and 8000<=x<y<=9450 and 250<=d<=350,r[:5])
    need(all(type(t) is int for t in [l,h,x,y,d,*w,*v]),"type")
    t=Q(d,1000)
    vals=[]
    for p in (w,v):
        need(len(p)==71 and p[66]==0,"stationary multiplier")
        need(min(p[11:31]+p[42:62])>=0 and min(p[12],p[43])>=10**6,"signs")
        def at(a,b):
            # Mixed polarization of the quadratic expected price in density.
            s=(a+b)/2
            q=(t-s)
            f=(p[63]+2*p[64]+p[65])*a*b+(p[68]+p[69])*(2*t*s-2*a*b)
            for i in (0,31):
                z=p[i:i+31]
                f+=z[0]+(z[1]+z[2])*s+(z[3]+z[4]+z[14])*a*b
                f+=z[5]*q+(z[6]+z[7])*(s*t-a*b)+(t-a)*(t-b)*z[12]
                f+=(s-a*b)*z[10]+(3*s/8+Q(1,32))*z[11]+s*z[13]/2
            return f
        a,b=Q(l,1000),Q(h,1000)
        bound=-ceil(max(at(a,a),at(a,b),at(b,b)))
        need(bound==direct.budget(p,t,a,b),"short price")
        vals.append(bound)
    value=min(vals)*128*((1+Q(x,10000))/2)**9/10**9
    need(value>=Q(1,1000),("target",value))
    return [min(vals),str(value),0]

def spectral(r):
    import alt55
    if len(r)==10:return spec.check(r) or alt55.check(r)
    l,h,x,y,d,w,v=r
    need(len(w)==len(v)==71,'short')
    args=x,y,w+[0]*44,v+[0]*44,Q(d,1000),Q(l,1000),Q(h,1000),0
    return spec.accepts(*args) or alt55.accepts(*args)

def algebra(r):
    if len(r)==7:return short(r)
    if r[7]==0:need(r[-2][66]==r[-1][66]==0,"stationary multiplier")
    return formula(r)

def replay(r):
    need(__debug__,"Enable assertions")
    if len(r)==10:return prod.check(r)
    if r[1]>310:
        import M374
        return M374.basic(r)
    if r[0]>=300:
        import M38
        return M38.basic(r)
    return direct.basic(r)

if __name__=='__main__':
    action=sys.argv.pop(1)
    loop({'spec':spectral,'price':algebra,'space':replay}[action],action)




