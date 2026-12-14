"""Nine only. Closed-box coverage and scales, assuming constituent proofs as in Audit50.md."""
from hashlib import sha256
from fractions import Fraction as F
from pathlib import Path
from itertools import pairwise,product
from collections import Counter
import json,runpy
root=Path(__file__).resolve().parents[1]
def need(c,*args):
    if not c:raise ValueError(*args)
def read(file,digest):
    b=(root/file).read_bytes()
    need(sha256(b).hexdigest().startswith(digest.lower()),file)
    return json.loads(b)
# a,m,w in ten-thousandths.
pieces=[]
def add(tag,x,y,l,h,u,v):
    need(0<=x<y<=10000 and 0<=l<h<=10000 and 0<=u<v<=10000)
    pieces.append((tag,((x,y),(l,h),(u,v))))
for name,digest in json.loads((root/'spectrum/outer40.json').read_text()).items():
    low=name.startswith('Low_')
    p=read(('outskirts/tables/' if low else 'lead/skytables/')+name,digest)
    add('low' if low else 'sky',*(p[i] for i in ('lo','hi','ml','mh','wl','wh')))
for t,file,sha,wm in [('55','nearjoint/table55.json','3cd4b08b32f95c0e',7500),
                     ('50','nearjoint/table50.json','2e630ddbe6e2be2e',6900),
                     ('band','rev9/Band.json','eab8059c4e6dbace',7500)]:
    for l,h,x,y,g,w,v in read(file,sha):
        if t=='band':need(w[66]==v[66]==0)
        add(t,x,y,10000-20*h,10000-20*l,0,wm)
add('major',3700,9500,4200,5500,6900,7500)
def cover(tags,x,y):
    applicable=[(tag,b) for tag,b in pieces if tag in tags]
    axes=[]
    for j,(lo,hi) in enumerate([(x,y),(5000,6000),(0,7500)]):
        endpoints={lo,hi}|{u for _,b in applicable for u in b[j] if lo<u<hi}
        axes.append(list(pairwise(sorted(endpoints))))
    count=Counter()
    for cell in product(*axes):
        match=[tag for tag,b in applicable if all(l<=u<v<=h for (u,v),(l,h) in zip(cell,b))]
        need(match,'uncovered',cell)
        count[match[0]]+=1
    print('closed cells',x,y,sum(count.values()),dict(count))
cover(['low','50','55','major'],2800,8000)
cover(['band'],8000,9450)
cover(['sky'],9450,9900)
need(F(256,102400)==F(1,400))
d=F(1,4)
need(min(F('.01')*F('.28')**2,F('.001'),F('.01'))>F('.000256')>d/1600)
need(min(F('.001'),F('.05')*(1-F('.99')**2))>F('.0001')>d*(1-F('.945')**2)/400)
need(min(F('.01'),F('.05'))>d/400)
print('PASS assembly .50 <= m <= .60')
runpy.run_path(str(root/'red/Assembly.py'),run_name='__main__')
