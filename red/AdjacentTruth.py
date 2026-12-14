"""Exact tests of all seven rows for every balanced 4-bit sign at a=4/5."""
from itertools import combinations
N=16
X=range(N)
U=5**6
T=[4**d*5**(6-d) for d in range(5)]
J=[9*(d-1)*4**d*5**(4-d) for d in range(5)]
def H(n):
    a=n+n%2
    b=2*n+1-a
    return U*T[a],U*T[b],U*J[a],U*J[b],T[a]*T[b],J[a]*T[b],T[a]*J[b]
chars=[[1-2*((x&s).bit_count()%2) for x in X] for s in X]
count=0
nz=[0]*4
for F in combinations(X,8):
    c=[2*sum(chi[x] for x in F) for chi in chars]
    g=[[sum(c[s]*chars[s][x] for s in X if s.bit_count()==n) for x in X] for n in range(1,5)]
    L=g[0]
    masses=[sum(v*v for v in q) for q in g]
    Z=[0]+[sum(l*a*b for l,a,b in zip(L,g[n-1],g[n])) for n in range(1,4)]
    for n in range(1,4):
        nz[n]+=int(Z[n]!=0)
        if N*Z[n]**2>(n+1)*masses[0]*masses[n-1]*masses[n]:raise ArithmeticError('norm')
    totals=[0]*7
    for l,v,w,x in zip(*g):
        e,o=v+x,l+w
        y,z=T[2]*v+T[4]*x,T[1]*l+T[3]*w
        i,j=J[2]*v+J[4]*x,J[1]*l+J[3]*w
        if o<0:o,z,l,j=-o,-z,-l,-j
        for k,value in enumerate((o*y*U,e*z*U,o*i*U,e*j*U,y*z,z*i,y*j)):
            totals[k]+=l*value-e*l*l*H(1)[k]
    if any(v!=H(2)[k]*Z[2]+H(3)[k]*Z[3] for k,v in enumerate(totals)):raise ArithmeticError('spectral')
    count+=1
print('PASS all balanced 4-bit signs',count,'nonzero edges by n',nz[1:])
