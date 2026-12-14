"""Replay the stationary order-9 certificates for 0.28 <= a <= 0.425.
Python standard library only. Run from anywhere with the original directory layout.
"""
import hashlib
import json
import sys
from fractions import Fraction as F
from itertools import pairwise,product
from pathlib import Path
from multiprocessing import Pool

HOME=Path(__file__).resolve().parent
sys.path.insert(0,str(HOME.parent))
from center.Spatial import audit
from spectrum.primary import upper

def need(x):
    if not x:raise ValueError("invalid table or incomplete coverage")

def unique(pairs):
    d=dict(pairs)
    need(len(d)==len(pairs))
    return d

def one(job):
    file,margin=job
    body=file.read_bytes()
    t=json.loads(body,object_pairs_hook=unique)
    need(set(t)=={'lo','hi','ml','mh','wl','wh','left','right','cuts'})
    bounds=tuple((t[l],t[h]) for l,h in [('lo','hi'),('ml','mh'),('wl','wh')])
    need(all(l<h for l,h in bounds))
    for side in ('left','right'):
        p=t[side]
        need(p[32]>0 and p[36]==p[37]==0)
        if p[30]:need(t['mh']<=5000 or t['wl']*10000>=t['mh']**2)
    z=upper(t)
    threshold=max(F(0),z)+margin
    leaves,depth,parts=audit(t,threshold,splits=0)
    need(leaves>0 and parts==1 and threshold-z>=margin)
    return file.name,bounds,z,threshold,leaves,depth,hashlib.sha256(body).hexdigest()

def coverage(boxes):
    axes=[]
    for i,(lo,hi) in enumerate([(2800,4250),(0,6000),(0,7500)]):
        edges=sorted({lo,hi}|{p for b in boxes for p in b[i] if lo<p<hi})
        axes.append(list(pairwise(edges)))
    total=0
    for cell in product(*axes):
        need(any(all(l<=x<y<=h for (l,h),(x,y) in zip(box,cell)) for box in boxes))
        total+=1
    return total

if __name__=="__main__":
    n=int(sys.argv[1]) if len(sys.argv)>1 else 1
    margin=F(sys.argv[2]) if len(sys.argv)>2 else F(1,100)
    need(1<=n<=3 and margin>=F(1,10000))
    files=sorted((HOME/'tables').glob('*.json'))
    jobs=[(f,margin) for f in files]
    if n>1:
        with Pool(n) as pool:rows=pool.map(one,jobs)
    else:rows=list(map(one,jobs))
    need(len(files)==8)
    count=coverage([x[1] for x in rows])
    for name,bounds,z,t,leaves,depth,digest in rows:
        print(name,bounds,"spectrum <=",z,"spatial >=",t,"leaves",leaves,"depth",depth,digest)
    print("PASS",len(files),"tables",count,"closed cells",sum(r[4] for r in rows),"leaves",
          "depth",max(r[5] for r in rows),"stationary 256 Delta9 >=",margin)
