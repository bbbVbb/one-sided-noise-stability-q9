"""Order-nine checks. Python 3.12, no optimization flags. No solver used."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import pairwise,product
import sys,subprocess,os,json,hashlib,multiprocessing as mp
if not __debug__:raise RuntimeError('enable assertions')
top=Path(__file__).resolve().parent
sys.path[:0]=[str(top),str(top/'spectrum')]
from verify_outer import unique
from spectrum import primary,adjacent
from center import Spatial
from lead import AdjacentSpace

def read(f):
 return json.loads(f.read_bytes(),object_pairs_hook=unique)
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def replay(task):
 f,mode=task
 t=read(f)
 if mode=='adj':
  assert t['mh']<=6000
  z=adjacent.upper(t)
  stats=AdjacentSpace.audit(t,z+Q(1,1000),3)
 elif mode in ('E','D'):
  from center import powerC as space
  if mode=='E':from spectrum import powerE as spec
  else:from spectrum import powerD as spec
  z=spec.upper(t)
  if mode=='E':
   # Index 74 only changes the spectral side. All following entries shift by one.
   t=dict(t)
   for k in ('left','right'):
    assert t[k][74]>=0
    t[k]=t[k][:74]+t[k][75:]
  stats=space.audit(t,z+Q(1,10000),0)
 else:
  z=primary.upper(t)
  stats=Spatial.audit(t,z+Q(1,10000),4)
 print('PASS',mode,f.name,sha(f),*stats,flush=True)
 return stats[0]
def box(t):return [(t[l],t[h]) for l,h in (('lo','hi'),('ml','mh'),('wl','wh'))]
def cover(group,target):
 boxes=[box(read(f)) for f in group]
 grid=[list(pairwise(sorted({x,y}|{v for b in boxes for v in b[i] if x<v<y}))) for i,(x,y) in enumerate(target)]
 n=0
 for cell in product(*grid):
  assert any(all(l<=x<y<=h for (l,h),(x,y) in zip(b,cell,strict=True)) for b in boxes),('uncovered',cell)
  n+=1
 print('PASS',len(group),'tables cover',n,'closed cells',target,flush=True)
def specs(mode):
 def tables(part):return sorted((top/part).glob('*.json'))
 sky=tables('lead/skytables')
 if mode=='ends':
  f=tables('outskirts/tables')
  g=[q for q in sky if read(q)['lo']>=9450]
  for files,ab in [(f,(2800,4250)),(g,(9450,9900))]:
   cover(files,[ab,(0,6000),(0,7500)])
   for j in files:assert min(read(j)[k][32] for k in ['left','right'])>0
  return [(p,mode) for p in f+g]
 if mode=='small':
  f=[q for q in sky if 4250<=read(q)['lo'] and read(q)['hi']<=7050 and read(q)['wh']<=5200]
  g=tables('high/joint/tables4400')+tables('high/joint/tables5200')
  cover(f,[(4250,6850),(0,6000),(0,5200)])
  cover(g,[(6800,9450),(0,6000),(0,5200)])
  return [(p,mode) for p in f]+[(p,'adj') for p in g]
 if mode in ('middle','partial'):
  fs=tables('middle')
  if mode=='middle':cover(fs,[(4250,8500),(0,3000),(5200,6770)])
  assert all(f.stem[0] in ('D','E') for f in fs)
  if mode=='middle':
   assert sum(f.stem[0]=='D' for f in fs)==95 and len(fs)==130
  return [(f,f.stem[0]) for f in fs]
 raise ValueError(mode)
def script(job):
 entry,*args=job.split()
 f=top/entry
 s=subprocess.run([sys.executable,'-B',f.name,*args],cwd=f.parent,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,env={**os.environ,'PYTHONUTF8':'1','OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'})
 txt=s.stdout.decode('utf-8','replace').strip()
 if s.returncode:raise RuntimeError(job,txt[-1800:])
 last=next((r for r in txt.splitlines() if r.startswith('checked 133 rows')),txt.splitlines()[-1])
 print('PASS',job,last[:160],flush=True)
base=['prior/lead/Cap.py','prior/audit6/small/check.py','prior/audit6/small/verify_bands.py','low/LowNineCheck.py','high/HighNine.py','major/ordered.py','major/first.py','near9/near9.py','near9/near9plus.py','near9/near9mix.py','rev9/level.py','rev9/high.py','rev9/patch.py','nearjoint/verify9.py','nearjoint/verify55.py','rev9/Band.py','outskirts/DirectReplay.py 1 3350']
add=['nearjoint/verify50.py','nearjoint/verify40.py','rev9/band40/Whole.py','low/m10/FirstLevel.py','low/m10/Audit.py']
slices=['rev9/m30/verify30.py','dual/Verify30High.py']
high=['span9/Kcheck.py --space','span9/Lcheck.py --space','low/m10/Ncheck.py --space','flipplus/Scheck.py']
sections={'base':base,'slices':slices,'add':add,'high':high}
modes=['base','ends','small','add','slices','middle','high']
def run(mode,nw):
 if mode=='inventory':
  for m in modes:
   if m in sections:
    for job in sections[m]:assert (top/job.split()[0]).is_file(),job
   else:specs(m)
  return
 if mode in sections:
  with mp.Pool(nw) as pool:pool.map(script,sections[mode],chunksize=1)
  print('PASS',mode,len(sections[mode]),'programs',flush=True)
 else:
  fs=specs(mode)
  with mp.Pool(nw) as pool:rows=pool.map(replay,fs,chunksize=1)
  print('PASS',mode,len(fs),'tables',sum(rows),'leaves',flush=True)
if __name__=='__main__':
 arg=sys.argv[1] if len(sys.argv)>1 else 'all'
 nw=int(sys.argv[2]) if len(sys.argv)>2 else 2
 for m in modes if arg=='all' else [arg]:run(m,nw)
 if arg=='all':print('PASS ALL SEVEN STAGES',flush=True)

