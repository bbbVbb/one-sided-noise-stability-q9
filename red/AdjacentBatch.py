"""Whole-rectangle certification of skytables and 5200, by independent PSD and spatial assembly."""
import sys,json
from fractions import Fraction as Q
from concurrent.futures import ProcessPoolExecutor,as_completed
from hashlib import sha256
from AdjacentPSD import ROOT,verify as psd,need,upper
from AdjacentSpatial import verify as spatial
from spectrum.primary import upper as skyupper
def unique(pairs):
    need(len(dict(pairs))==len(pairs))
    return dict(pairs)
def read(f):return json.loads(f.read_bytes(),object_pairs_hook=unique)
def digest(f):return sha256(f.read_bytes()).hexdigest()
def skyjobs():
    fs=sorted((ROOT/'lead'/'skytables').glob('*.json'))
    allrows=[]
    for f in fs:
        t=read(f)
        if t['lo']<4250 or t['hi']>7050:continue
        if [t[k] for k in ('ml','mh','wl')] != [0,6000,0] or t['wh'] not in [4400,5200]:continue
        allrows.append((f,t))
    h=4250
    for f,t in allrows:
        if t['wh']==5200:
            need(t['lo']==h<t['hi'],f.name)
            h=t['hi']
    need(h==7050)
    return [(f,digest(f),None,1) for f,t in allrows]
def stripjobs():
    root=ROOT/'high'/'joint'
    rows=read(root/'manifest5200.json')['tables']
    for f0 in rows:
        f=root/'tables5200'/f0['file']
        need(digest(f)==f0['sha256'])
        need(Q(f0['upper'])+Q(1,1000)==Q(f0['threshold']))
    need(len(rows)==len(set(x['file'] for x in rows))==len(list((root/'tables5200').glob('*.json')))==38)
    return [(root/'tables5200'/x['file'],x['sha256'],Q(x['upper']),x['counts'][2]) for x in rows]
def work(job):
    f,s,z,n=job
    need(digest(f)==s)
    t=read(f)
    if z is None:
        mode='sky'
        u=skyupper(t)
        v=u+Q(1,10000)
        t['ticks']=[200,400]
        for end in ('left','right'):
            t[end][40:40]=[0]*7
    else:
        mode='5200'
        u=upper(t)
        need(z==u,'spectral',f)
        v=u+Q(1,1000)
    k,g=psd(t,u,diagonal_only=mode=='sky')
    tries=[]
    while n<=8:
        try:
            c=sum(spatial(t,v,i,n) for i in range(n))
            need(digest(f)==s)
            return mode,f.name,s,str(u),str(v),k,c,n
        except ArithmeticError as e:
            tries.append(str(e))
            n*=2
    raise ArithmeticError(f.name,tries)
if __name__=='__main__':
    mode=sys.argv[1] if len(sys.argv)>1 else 'all'
    jobs=(skyjobs() if mode in ('all','sky') else [])+(stripjobs() if mode in ('all','5200') else [])
    if len(sys.argv)>2:jobs=[x for x in jobs if x[0].name[:4] in sys.argv[2:]]
    stats={}
    failed=[]
    print('jobs',len(jobs),flush=True)
    with ProcessPoolExecutor(max_workers=6) as pool:
        pending={pool.submit(work,job):job for job in jobs}
        for task in as_completed(pending):
            job=pending[task]
            try:
                result=task.result()
                print('PASS',*result,flush=True)
                stats.setdefault(result[0],[]).append(result[-2])
            except Exception as e:
                print('FAILED',job[0].name,str(e)[:280],flush=True)
                failed.append(job[0].name)
    need(not failed,'unresolved',failed)
    print('PASS batch',{k:(len(v),sum(v)) for k,v in stats.items()})

