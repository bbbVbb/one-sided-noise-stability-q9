"""Exact rerun of a contiguous strip of stationary adjacent-level tables."""
import argparse,json,sys,hashlib,time
from pathlib import Path
from fractions import Fraction as Q
root=Path(__file__).resolve().parents[2]
home=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from spectrum.adjacent import upper
from lead.AdjacentSpace import audit

def checksum(x):
    return hashlib.sha256(x).hexdigest()

def unique(pairs):
    if len(dict(pairs))!=len(pairs):raise ValueError("duplicate key")
    return dict(pairs)

def verify(strip,a,b):
    directory=home/('tables'+str(strip))
    files=sorted(directory.glob('*.json'))
    materials=[root/'spectrum'/p for p in ('adjacent.py','primary.py')]+[root/'lead'/'AdjacentSpace.py']
    hashes=[checksum(x.read_bytes()) for x in materials]
    results=[]
    knots=a
    before=None
    now=time.perf_counter()
    for file in files:
        raw=file.read_bytes()
        t=json.loads(raw.decode('utf-8-sig'),object_pairs_hook=unique)
        if t['lo']!=knots or t['hi']<=knots:raise ValueError('gap or overlap',file,knots)
        if [t[x] for x in ('ml','mh','wl','wh')] != [0,6000,0 if strip==4400 else 4400,strip]:
            raise ValueError('wrong box',file)
        if before is not None and (t['cuts']!=before['cuts'] or t['left']!=before['right']):
            raise ValueError('not continuous',file)
        before=t
        knots=t['hi']
        tic=time.perf_counter()
        z=upper(t)
        threshold=z+Q(1,1000)
        counts=audit(t,threshold,splits=3)
        results.append(dict(file=file.name,sha256=checksum(raw),upper=str(z),threshold=str(threshold),counts=counts))
        print('PASS',strip,file.name,z,counts,round(time.perf_counter()-tic,3),flush=True)
    if knots!=b or not results:raise ValueError('endpoints',knots,b)
    if files!=sorted(directory.glob('*.json')) or any(checksum(f.read_bytes())!=r['sha256'] for f,r in zip(files,results)):
        raise ValueError('tables changed')
    if hashes!=[checksum(x.read_bytes()) for x in materials]:
        raise ValueError('verifier source changed')
    report=dict(strip=strip,range=[a,b],verifiers={x.name:v for x,v in zip(materials,hashes)},tables=results)
    data=(json.dumps(report,sort_keys=True,indent=2)+'\n').encode()
    (home/f'manifest{strip}.json').write_bytes(data)
    print('PASS strip',strip,'tables',len(results),'time',round(time.perf_counter()-now,2),'manifest',checksum(data),flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('strip',type=int,choices=[4400,5200])
    ap.add_argument('--lo',type=int,default=6800)
    ap.add_argument('--hi',type=int,default=9450)
    a=ap.parse_args()
    verify(a.strip,a.lo,a.hi)
