"""Cross-check joint coverage and scales. Assumes each constituent proof.
All rectangle coordinates converted to millionths. No imports from proof code.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import factorial
import json
R=Path(__file__).resolve().parents[1]
def rows(file):return json.loads((R/file).read_bytes())
def need(ok,*msg):
    if not ok:raise ArithmeticError(*msg)
rect=[]
def add(tag,l,h,u,v):
    need(0<=l<h<=200000 and 0<=u<v<=10**6)
    rect.append((tag,l,h,u,v))
def knot(tag,l,h,seq):
    for a,b in zip(seq,seq[1:]):add(tag,l,h,a[0],b[0])

add('low',0,200000,0,190000)
for l,h,data in rows('near9/near9_table.json'):knot('near',10000*l,10000*h,data)
knot('plus',120000,150000,rows('near9/near9plus_table.json'))
knot('mix',150000,200000,rows('near9/near9mix_table.json'))
knot('patch',150000,180000,rows('rev9/patch_table.json'))
for l,h in [(930,935),(935,940),(940,960),(960,1000)]:add('high',150000,200000,1000*l,1000*h)
for l,h,x,y,*rest in rows('nearjoint/table9.json'):add('critical',1000*l,1000*h,100*x,100*y)
ds=sorted({d for _,l,h,u,v in rect for d in [l,h]})
aa=sorted({a for _,l,h,u,v in rect for a in [u,v]})
need(ds[0]==aa[0]==0 and ds[-1]==200000 and aa[-1]==1000000)
need(150000 in ds and 180000 in ds and {280000,320000,930000}<=set(aa))
def contains(tagset,l,h,u,v):
    return any(tag in tagset and d1<=l<=h<=d2 and a1<=u<=v<=a2 for tag,d1,d2,a1,a2 in rect)
count=0
for l,h in zip(ds,ds[1:]):
    for u,v in zip(aa,aa[1:]):
        count+=1
        if v<=190000:tags={'low'}
        elif h<=150000 or v<=280000:tags={'near','plus','mix'}
        elif u>=930000:tags={'high'}
        elif h<=180000 and v<=320000:tags={'patch'}
        else:tags={'critical'}
        need(contains(tags,l,h,u,v),tags,l,h,u,v)
print('density intervals',len(ds)-1,'noise intervals',len(aa)-1,'closed cells',count)
print('rectangles',{k:sum(t==k for t,*_ in rect) for k in sorted({t for t,*_ in rect})})
# D/d lower bounds on [.28,.93] at left endpoint, right endpoint,
# interior points in patch, and interior critical points respectively.
b=[(1-Q('.28'))/200,256*(1-Q('.93'))/500,(1-Q('.32'))/200,Q('.001')/Q('.20')]
need(min(b)==Q(17,5000)>Q(1,1600))
print('D/d at extreme and critical cases',*(str(t) for t in b))
need(Q(256,102400)==Q(1,400) and Q(256,4000)>Q(1,400))
need(sum(Q(7,2)**i/factorial(i) for i in range(11))>Q(200,7))
need(4*Q('.07')*Q('3.5')==Q('.98')<1)
print('PASS assembly, using already audited constituent statements')
