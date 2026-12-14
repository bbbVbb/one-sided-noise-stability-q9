"""Independent direct checks and exact stitching at a = .335."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product,pairwise
import json
from verify_outer import TOP,need,unique
from verify_gram import gram,bern,powers
from center import Spatial
from spectrum.primary import upper
from spectrum.alternative import accepts

def main():
    directory=TOP/'outskirts'/'anchors'/'3350'
    boxes=[]
    checks=[]
    dimensions=((0,6000),(0,7150))
    for file in sorted(directory.glob("*.json")):
        raw=file.read_bytes()
        t=json.loads(raw,object_pairs_hook=unique)
        need(set(t)==set("lo hi ml mh wl wh cuts left right".split()),"unexpected fields")
        need(t["lo"]==t["hi"]==3350 and t["left"]==t["right"] and t["left"][32]==0,file.name)
        box=((t["ml"],t["mh"]),(t["wl"],t["wh"]))
        need(all(l<=x<y<=h for (x,y),(l,h) in zip(box,dimensions)),file.name)
        if t["left"][30]:
            need(t["mh"]<=5000 or t["mh"]**2<=10000*t["wl"],"LD row")
        boxes.append(box)
        val=upper(t)
        info={}
        need(accepts(t,val,info),("independent spectral check",file.name))
        threshold=val+F(1,1000)
        checks.append((file.name,t,threshold))
        print("table",file.name,box,"spectrum",val,"threshold",threshold,
              "spectral rectangles",info["nodes"],sha256(raw).hexdigest(),flush=True)
    need(len(checks)==4,"number of inputs")
    axes=[sorted(set(d)|{v for b in boxes for v in b[i]}) for i,d in enumerate(dimensions)]
    counts=[0,0,0]
    for cell in product(*(pairwise(a) for a in axes)):
        (ml,mh),(wl,wh)=cell
        if any(all(x<=l<h<=y for (x,y),(l,h) in zip(b,cell)) for b in boxes):
            counts[0]+=1
        elif mh<=4200 and 64*wl>450000:
            counts[1]+=1
            print("excluded by Maj5",cell)
        elif 3900<=ml<mh<=6200 and wl>=7000:
            counts[2]+=1
            print("majority criterion",cell)
        else:
            raise ArithmeticError(("gap",cell))
    print("COVER boxes, excluded, majority",counts,flush=True)
    for mode in ("standard","Gram"):
        if mode=="Gram":
            Spatial.bern,Spatial.powers,Spatial.quartic=bern,powers,gram
        total=0
        depth=0
        for name,t,threshold in checks:
            a,b,n=Spatial.audit(t,threshold,splits=0)
            need(a>0 and n==1,name)
            total+=a
            depth=max(b,depth)
            print(mode,name,a,b,n,flush=True)
        print("PASS",mode,total,depth,flush=True)

if __name__=="__main__":
    main()
