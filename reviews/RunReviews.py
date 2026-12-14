"""Run the embedded review programs, after checking package integrity."""
from pathlib import Path
import os,re,subprocess,sys
if not __debug__:raise RuntimeError('Assertions required')
tree=Path(__file__).resolve().parents[1]
names=['Manuscript','Extreme','SliceFinal','TailFinal','Binary','HighAnalytic','DyadicAudit']
def run(name):
    md=(tree/'reviews'/(name+'.md')).read_text(encoding='utf-8-sig')
    entries=re.findall(r'^(?:~~~|\x60{3})(js|javascript|python)\n(.*?)^(?:~~~|\x60{3})\s*$',md,re.M|re.S)
    assert len(entries)==1, name
    lang,source=entries[0]
    command=[sys.executable,'-B','-'] if lang=='python' else ['node','-']
    if name=='DyadicAudit':
        k=int(sys.argv[1]) if len(sys.argv)>1 else 4
        assert 1<=k<=32 and source.count('ThreadPoolExecutor(10)')==1
        source=source.replace('ThreadPoolExecutor(10)',f'ThreadPoolExecutor({k})')
    p=subprocess.run(command,cwd=tree,input=source,encoding='utf8',text=True,env={**os.environ,'PYTHONUTF8':'1'},capture_output=True)
    if p.returncode:raise RuntimeError(name,p.stderr[-1500:],p.stdout[-700:])
    print(p.stdout.rstrip(),flush=True)
    print('PASS embedded',name,flush=True)
for x in names:run(x)
print('PASS all seven independent review blocks')

