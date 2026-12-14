"""Check the rectangular union of stationary certificates and reverify each table."""
import argparse,sys,json,time
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from itertools import product,pairwise
from checkstrip import checksum,unique,home,root,upper,audit

def cover(boxes,target,full=True):
    grid=[]
    for i,end in enumerate(target):
        for row in boxes:
            x,y=row[i]
            if not end[0]<=x<y<=end[1]:raise ValueError('outside',row,target)
        knots=sorted(set(end).union(*(b[i] for b in boxes)))
        grid.append(list(pairwise(knots)))
    stats=Counter()
    for cell in product(*grid):
        mult=sum(all(x<=a and b<=y for (a,b),(x,y) in zip(cell,row)) for row in boxes)
        stats[mult]+=1
        if full and mult!=1:raise ValueError('invalid cover',cell,mult)
        if mult!=1:print('issue',cell,mult,flush=True)
    print('cover',target,'multiplicities',dict(stats),flush=True)

def readtable(path):
    raw=path.read_bytes()
    t=json.loads(raw.decode('utf-8-sig'),object_pairs_hook=unique)
    box=tuple((t[l],t[h]) for l,h in [('lo','hi'),('ml','mh'),('wl','wh')])
    return path,checksum(raw),t,box

def run(part,partial=False):
    directory=home/f'tables{part}'
    materials=[root/'spectrum'/p for p in ('adjacent.py','primary.py')]+[root/'lead'/'AdjacentSpace.py']
    hashes=[checksum(x.read_bytes()) for x in materials]
    tables=[readtable(p) for p in sorted(directory.glob('*.json'))]
    target=((6800,9450),(0,6000),(0 if part==4400 else 4400,part))
    cover([box for _,_,_,box in tables],target,not partial)
    if partial:return
    results=[]
    start=time.perf_counter()
    for path,sha,t,box in tables:
        tic=time.perf_counter()
        z=upper(t)
        threshold=z+F(1,1000)
        counts=audit(t,threshold,splits=3)
        results.append(dict(file=path.name,sha256=sha,upper=str(z),threshold=str(threshold),counts=counts))
        print('PASS',part,path.name,z,counts,round(time.perf_counter()-tic,3),flush=True)
    if [readtable(p) for p in sorted(directory.glob('*.json'))]!=tables:raise ValueError('table change')
    if [checksum(x.read_bytes()) for x in materials]!=hashes:raise ValueError('source change')
    result=dict(strip=part,range=[6800,9450],verifiers={x.name:v for x,v in zip(materials,hashes)},tables=results)
    raw=(json.dumps(result,sort_keys=True,indent=2)+'\n').encode()
    (home/f'manifest{part}.json').write_bytes(raw)
    print('PASS',part,len(tables),checksum(raw),'seconds',round(time.perf_counter()-start,2),flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('part',choices=[4400,5200],type=int)
    ap.add_argument('--inventory',action='store_true')
    args=ap.parse_args()
    run(args.part,args.inventory)
