"""Direct (nonstationary) checks at fixed a. No optimizer or floats required."""
from fractions import Fraction as F
from pathlib import Path
import hashlib,json,sys
from itertools import product,pairwise
from multiprocessing import Pool
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent))
from center.Spatial import audit
from spectrum.primary import upper

def need(x,*args):
    if not x:raise ValueError(*args)
def unique(row):
    result=dict(row)
    need(len(row)==len(result))
    return result
def one(file):
    body=file.read_bytes()
    t=json.loads(body,object_pairs_hook=unique)
    a=int(file.parent.name)
    need(t['lo']==t['hi']==a and t['left']==t['right'])
    need(t['left'][32]==0)
    z=upper(t)
    target=z+F(1,1000)
    result=audit(t,target,splits=0)
    box=((t['ml'],t['mh']),(t['wl'],t['wh']))
    need(all(l<h for l,h in box))
    return a,box,z,result,file.name,hashlib.sha256(body).hexdigest()
def check(mass,a):
    wh=6000 if a==4250 else 7150
    axes=[]
    for i,(lo,hi) in enumerate([(0,6000),(0,wh)]):
        edges={lo,hi}|{z for box in mass for z in box[i] if lo<z<hi}
        axes.append(list(pairwise(sorted(edges))))
    count=empty=maj=0
    for cell in product(*axes):
        if any(all(l<=x<y<=h for (l,h),(x,y) in zip(box,cell))for box in mass):
            count+=1
            continue
        (ml,mh),(wl,w)=cell
        if a in (3300,3350,3400) and mh<=4200 and F(wl,10000)>F(45,64):
            # Maj5 lemma (R2, audit6/small).
            empty+=1
        elif a in (3350,3400) and 3900<=ml<=mh<=6200 and wl>=7000:
            # Full majority criterion, already gives Delta9>10^-6.
            maj+=1
        else:raise ValueError('uncovered',a,cell)
    return count,empty,maj
if __name__=='__main__':
    workers=int(sys.argv[1]) if len(sys.argv)>1 else 1
    params=list(map(int,sys.argv[2:])) or [3200,3300,3350,4250]
    need(1<=workers<=3)
    jobs=sorted(f for a in params for f in (home/'anchors'/str(a)).glob('*.json'))
    if workers==1:rows=list(map(one,jobs))
    else:
        with Pool(workers) as pool:rows=pool.map(one,jobs)
    for a in params:
        need(a in (3200,3300,3350,3400,4250))
        group=[u for u in rows if u[0]==a]
        for _,box,z,counts,file,digest in group:print(file,box,z,*counts,digest)
        result=check([u[1] for u in group],a)
        print('PASS',a,'tables',len(group),'leaves',sum(r[3][0]for r in group),
              'depth',max(r[3][1]for r in group),'cells (LP, empty, majority)',result)

