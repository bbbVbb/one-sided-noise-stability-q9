"""Cross-check frozen inputs and review evidence without running the long proofs.
Run from the extracted root after checking SHA256SUMS.
"""
from pathlib import Path
from hashlib import sha256
from collections import Counter
import json,re,subprocess,sys
if not __debug__:raise RuntimeError('Assertions required')
d=Path(__file__).resolve().parents[1]
def rd(p):return (d/p).read_text(encoding='utf-8-sig')
def digest(p):return sha256((d/p).read_bytes()).hexdigest()
def rows(part):return rd('logs/'+part+'.log').splitlines()
def chklog(part):
    r=rows(part)
    assert r and not any('FAIL' in line or 'Traceback' in line for line in r)
    return r
P={}
for k in ('logs/payload.sha256','span9/KLSN.sha256','flipplus/S85.sha256','rev9/band40/Whole.sha256'):
    n=0
    for line in rd(k).splitlines():
        h,x=line.split(None,1)
        p=d/x
        if not p.is_file():p=(d/k).parent/x
        assert p.is_file() and digest(p)==h.lower(),x
        n+=1
        if k.startswith('logs/'):P[x]=h.lower()
    print('PASS',k,n)
assert len(P)==537
def data(p):
    assert p in P
    return json.loads(rd(p))
for i,mm in [(1,[3900,6170,13600,7000]),(4,[6170,6200,13600,7000]),(2,[4200,5500,13400,6900])]:
    x,y,z,t,w=data('major/caps%d.json'%i)['bounds']
    assert [x,y,t,w]==mm
print('PASS required caps parameters')
iso=chklog('isolated')
assert iso[-1]=='PASS ALL SEVEN STAGES'
for item in ['base 17 programs','add 5 programs','slices 2 programs','high 4 programs','ends 40 tables 18218 leaves','small 67 tables 113332 leaves','middle 130 tables 252495 leaves']:
    assert 'PASS '+item in iso
def per(lines):
    return Counter(s for s in lines if s.startswith('PASS ') and s.split()[1] in ['ends','small','adj','D','E'] and '.json ' in s)
scope=per(iso)
assert len(scope)==sum(scope.values())==237
assert scope==per([s for k in ['ends','small','mid-1','mid-2'] for s in chklog(k)])
byname={(Path(k).name,h) for k,h in P.items()}
for s in scope:
    _,kind,path,h,*stats=s.split()
    assert (path,h) in byname and len(stats)==3
print('PASS 237 table records against both runs and the input digests')
mid=chklog('mid-all-cross')
assert mid[-1]=='PASS 130 tables 331548 controls'
checked=set();total=0
for ln in mid[:-1]:
    if not ln.startswith('PASS ') or '.json ' not in ln:continue
    _,nm,D,K,N,n=ln.split()
    D,K,N,n=map(int,(D,K,N,n))
    t=data('middle/'+nm)
    assert D==t['dim'] and K>D and N==2*D+5 and n==D*(N+1)
    assert nm not in checked
    checked.add(nm);total+=n
assert checked=={s.split()[2] for s in scope if s.split()[1] in ('D','E')} and total==331548
print('PASS 130 cross-checked middle tables')
a=chklog('dyadic')
assert a[-1]=='PASS dyadic endpoints 70 spatial leaves 208853'
seen=set()
for row in a[:-1]:
    ok,name,b,u,h,n=row.split()
    assert ok=='PASS' and (h,u) not in seen and (name+'.json',h) in byname
    seen.add((h,u))
assert len(seen)==70 and len({s[0] for s in seen})==35 and sum(int(s.split()[-1]) for s in a[:-1])==208853
print('PASS dyadic endpoint log')
big=chklog('big-all')
expect={'9':(74,10911),'55':(49,7646),'50':(33,7058),'40':(49,8555),'30':(133,27827),'H':(85,18790),'B':(7,1053),'W':(13,2047)}
seen=set();nint=0;nt=Counter()
for line in big[:-1]:
    ok,k,idx,leaf,count,z=line.split(maxsplit=5)
    assert ok=='PASS' and (k,idx) not in seen and 1<=int(idx)<=expect[k][0] and int(count)>0
    nt[k]+=int(leaf); nint+=int(count); seen.add((k,idx))
assert len(seen)==443 and sum(nt.values())==83887 and all(nt[k]==v[1] for k,v in expect.items())
assert big[-1].startswith('PASS all 443 83887 '+str(nint)+' ')
print('PASS 443 two-slice rows, 83887 leaves,',nint,'compared positions')
blocks=chklog('reviews')
assert blocks[-1]=='PASS all seven independent review blocks'
assert [s.split()[-1] for s in blocks if s.startswith('PASS embedded ')]==['Manuscript','Extreme','SliceFinal','TailFinal','Binary','HighAnalytic','DyadicAudit']
print('PASS review log')
for nm in ['Manuscript','Extreme']:
    code=re.findall(r'^~~~javascript\n(.*?)^~~~',rd('reviews/'+nm+'.md'),re.M|re.S)
    assert len(code)==1
    p=subprocess.run(['node','-'],input=code[0],cwd=d,text=True,encoding='utf8',stdout=subprocess.PIPE,check=True)
    print('PASS',nm,p.stdout.strip().splitlines()[-1][:70])
print('PASS cross-checks of evidence. Run verify.py all for the proof checks.')

