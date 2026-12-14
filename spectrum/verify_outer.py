"""Coverage, two spectral checks and a spatial replay for 40 order-9 tables."""
from fractions import Fraction as F
from pathlib import Path
from itertools import pairwise, product
from hashlib import sha256
from time import perf_counter
import sys, json
TOP=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(TOP))
from center.Spatial import audit
from spectrum.primary import upper,check_table
from spectrum.alternative import accepts

REGIONS=(('lead/skytables',9450,9900,32),('outskirts/tables',2800,4250,8))
MARGIN=F(1,10000)

def need(x,msg):
    if not x:
        raise ArithmeticError(msg)

def unique(items):
    out=dict(items)
    need(len(out)==len(items),"duplicate key")
    return out

def prepare():
    jobs=[]
    files40=json.loads(Path(__file__).with_name("outer40.json").read_text(),object_pairs_hook=unique)
    need(len(files40)==40,"manifest")
    for folder,lo,hi,n in REGIONS:
        files=sorted(f for f in (TOP/folder).glob("*.json") if f.name in files40)
        need(len(files)==n,("number of tables",folder))
        boxes=[]
        axes=[(lo,hi),(0,6000),(0,7500)]
        for f in files:
            data=f.read_bytes()
            need(sha256(data).hexdigest()==files40[f.name],("digest",f.name))
            t=json.loads(data,object_pairs_hook=unique)
            need(set(t)==set("lo hi ml mh wl wh cuts left right".split()),"unexpected fields")
            check_table(t)
            box=((t['lo'],t['hi']),(t['ml'],t['mh']),(t['wl'],t['wh']))
            need(all(v0<=x<y<=v1 for (x,y),(v0,v1) in zip(box,axes)),("box",box))
            for side in ('left','right'):
                p=t[side]
                need(p[32]>0,("row 32",f.name))
                if p[30]:
                    need(t['mh']<=5000 or t['wl']*10000>=t['mh']**2,("LD",f.name))
            boxes.append(box)
            jobs.append((f.name,t,sha256(data).hexdigest()))
        # Check each closed elementary a,m,w cell, including boundaries.
        cells=0
        grid=[sorted({q for b in boxes for q in b[i]}|set(axis)) for i,axis in enumerate(axes)]
        for cell in product(*(pairwise(x) for x in grid)):
            need(any(all(x<=l<h<=y for (l,h),(x,y) in zip(cell,b)) for b in boxes),
                 ("uncovered",folder,cell))
            cells+=1
        print("COVER",folder,axes,len(boxes),"tables",cells,"cells",flush=True)
    need({job[0] for job in jobs}==set(files40),"missing manifest table")
    return jobs

def run(job):
    name,t,digest=job
    start=perf_counter()
    S=upper(t)
    info={}
    need(accepts(t,S,info=info),("independent spectral cap",name))
    threshold=S+MARGIN
    leaves,depth,count=audit(t,threshold,splits=6)
    need(leaves>=count>0,("spatial audit",name))
    q=min(t['left'][32],t['right'][32])
    print("PASS",name,"32min",q,"spectrum",S,"spatial",threshold,
          "leaves",leaves,"depth",depth,"parts",count,"alt",info["nodes"],
          digest,round(perf_counter()-start,3),flush=True)
    return leaves,depth,count,q,S,info["nodes"]

if __name__=="__main__":
    jobs=prepare()
    if len(sys.argv)>1:
        jobs=[job for job in jobs if job[0] in sys.argv[1:]]
        need(bool(jobs),"bad filenames")
    results=[]
    errors=[]
    for job in jobs:
        try:
            results.append(run(job))
        except Exception as exc:
            print("FAIL",job[0],repr(exc)[:300],flush=True)
            errors.append(job[0])
    need(not errors,errors)
    print("TOTAL",len(results),"margin",MARGIN,"leaves",sum(x[0] for x in results),
          "maxdepth",max(x[1] for x in results),"parts",sum(x[2] for x in results),
          "p32min",min(x[3] for x in results),"alt_nodes",sum(x[5] for x in results))
