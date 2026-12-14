"""Additional high-correlation spatial replay with dyadic intervals."""
from pathlib import Path
from hashlib import sha256
import sys,json,subprocess,ast,concurrent.futures
from fractions import Fraction
if not __debug__:raise RuntimeError('enable assertions')
M=Path(__file__).resolve().parent
P=M.parent
def digest(p):return sha256(p.read_bytes()).hexdigest()
def process(job):
 folder,name,t,sha,wt=job
 directory=P/folder
 is_skew=folder=='flipplus'
 path=directory/('SkewSpace.js' if is_skew else 'FourSpace.js')
 assert digest(path)==('d370bd8f8792cdcb5197b114e759e0126782fc7e4eda0d58870c7aed2e7f6f8d' if is_skew else 'd20bb284a00d72c567aa4d3b50677045d63b705874beabaadd0b7e903037fe08')
 data=directory/(name+'.json')
 assert digest(data)==sha
 obj=json.loads(data.read_bytes())
 assert wt in (obj['w'],obj['wh'])
 for k,z in obj['multipliers'].items():
  assert type(z)==int and abs(z)<2**50
  if k.startswith('cut') or k.startswith('grad'):
   v=k[3:] if k.startswith('cut') else k.split(',')[1]
   assert (Fraction(v)*10**9).denominator==1 and abs(Fraction(v))<=1
 assert (Fraction(t)*10**8).denominator==1
 t=str(int(Fraction(t)*10**8)).zfill(9);t=t[:-8]+'.'+t[-8:]
 raw=path.read_text(encoding='utf-8-sig')
 start=raw.index('class Ball {')
 end=raw.index('function strictCore(){',start)
 src=raw[:start]+(M/'Dyadic.cjs').read_text(encoding='utf-8-sig')+'\n'+raw[end:]
 src=src.replace('let t=Math.floor(dn(v)*16777216);','let t=Number(v.l >> 56n);')
 src=src.replace('need(y>0 && y<.26);','if(y===0)return nc(0);need(y>0 && y<.26);')
 assert src.count('v.l >> 56n')==src.count('if(y===0)return nc(0);')==1
 p=subprocess.run(['node','--single-threaded','--single-threaded-gc','-',name,t,str(obj['bound4']),str(wt)],cwd=directory,input=src,encoding='utf8',capture_output=True)
 if p.returncode:raise RuntimeError(name,wt,p.stdout,p.stderr[-1500:])
 last=p.stdout.splitlines()[-1]
 assert last.startswith('PASS '+name+' bound ') and ' leaves ' in last
 print('PASS',name,t,wt,sha,last.split()[-1],flush=True)
 return int(last.split()[-1])
def jobs():
 done={}
 for folder,ls,rs in [('span9','KT.py',(610,677)),('span9','LT.py',(520,610)),('low/m10','NT.py',(520,610)),('flipplus','S85.json',(610,677))]:
  path=P/folder/ls
  rows=json.loads(path.read_bytes()) if ls.endswith('json') else ast.literal_eval(path.read_text(encoding='utf-8-sig').split('=',1)[1])
  for row in rows:
   if ls=='KT.py':
    a,l,h,sha=row;name=f'K_{a}_300_610_677'
   elif ls=='S85.json':name,l,sha=row;h=l
   else:a,name,l,h,sha=row
   for wt,t in zip(rs,[l,h],strict=True):
    if (sha,wt) in done:
     assert done[sha,wt]==(name,Fraction(t));continue
    done[sha,wt]=name,Fraction(t)
    yield folder,name,t,sha,wt
if __name__=='__main__':
 js=list(jobs())
 assert len(js)==70
 if len(sys.argv)>2:js=[js[int(s)] for s in sys.argv[2:]]
 with concurrent.futures.ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 4) as pool:
  count=sum(pool.map(process,js))
 print("PASS dyadic endpoints",len(js),"spatial leaves",count)

