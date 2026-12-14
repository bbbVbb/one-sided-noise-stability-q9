"""Exact verification extending nearjoint with unrestricted slice level bound 1/2."""
from pathlib import Path
import sys, json
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'nearjoint'))
import verify9 as V
from fractions import Fraction as Q
from math import ceil
AT=V.AT
WT=V.WT
def price(w,d0,d):
    return V.cost(w,d0,d)+(Q(1,2)-V.A)*(w[11]+w[42])*d
def budget(w,d0,lo,hi):
    b,c,e=[price(w,d0,z) for z in (lo,(lo+hi)/2,hi)]
    return -ceil(max(b,e,2*c-(b+e)/2))
def check(row):
    L,D,x,y,h,w,v=row
    assert all(type(z) is int for z in [L,D,x,y,h,*w,*v])
    assert L==150 and D==250 and 8000<=x<y<=9450 and h==225
    w=tuple(w);v=tuple(v);a=Q(x,AT);d=Q(h,1000)
    for z in (w,v):
        assert len(z)==71
        assert z[66]==0
        for i in [0,31]:
            assert min(z[i+11:i+31])>=0 and z[i+12]>=10**6
        assert budget(z,d,Q(L,1000),Q(D,1000))*128*((1+a)/2)**9>=WT//1000
    assert V.spec(x,y,w,v)[0]==0
    ok,ct=V.spatial(x,y,w,v,d)
    assert ok,(L,D,x,y,h)
    return ct

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Assertions required")
    rows=json.loads(Path(__file__).with_name('Band.json').read_text())
    x=8000
    total=0
    for z in rows:
        assert z[2]==x
        leaves=check(z)
        total+=leaves
        x=z[3]
        print(*z[:5],leaves,flush=True)
    assert x==9450
    print("PASS",len(rows),"segments",total,"spatial leaves")

