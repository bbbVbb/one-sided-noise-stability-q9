"""Independent coverage and complete validation of Protocol40 extension.
Default mode recomputes all checks from scratch.
The flag --ledger is only for the local development cache, never a trusted input.
"""
from pathlib import Path
from itertools import groupby
from fractions import Fraction as Q
import hashlib,json,sys
from check30 import A,B,P,root,tag,need,tables
from audit30 import algebra,spectral,replay

fixed={"direct":(250,300,700,9000),"whole":(250,300,750,9000),"m38":(300,310,705,9062),"m374":(300,313,705,9062)}

def assert_form(name,r):
    u,v,x,y,d=r[:5]
    if name in fixed:
        a,b,s,c=fixed[name]
        need(a<=u<v<=b and 8000<=x<y<=9450 and a<=d<=b,r[:5])
        need(len(r)==7 or (len(r)==10 and r[5:8]==[0,s,0]),'direct type')
        need(r[-1][66]==r[-2][66]==0,"direct requires zero derivative row")
    else:
        need(len(r)==10 and 300<=u<v<=350 and 4200<=x<y<=9450 and r[7]==1,r[:8])
        if name=="mid":need(520<=r[5]<r[6]<=650,"mid")
        if name=="high":need(r[5]==650 and r[6] in (688,704),"high")

def runs(seq):
    start=prev=None
    for v in seq:
        if start is None:start=v
        elif v>prev+1:
            yield (start,prev+1)
            start=v
        prev=v
    if start is not None:yield (start,prev+1)

def cover(name,rows):
    # Exact integer grid rectangles in d,w,a. For the direct table we
    # also require every high-correlation cell (>=.90) to have no w limit.
    base,last=(8000,9450) if name in fixed else (4200,9450)
    ds=range(*fixed[name][:2]) if name in fixed else range(300,350)
    def wrange(d):
        if name=="mid":return range(520,650)
        if name=="high":return range(650,704 if d<325 else 688)
        return range(2)
    active={(d,w):0 for d in ds for w in wrange(d)}
    target=(1<<(last-base))-1
    for r in rows:
        assert_form(name,r)
        u,v,x,y=r[:4]
        mask=((1<<(y-x))-1)<<(x-base)
        if name in fixed:ws=range(2 if len(r)==7 else 1)
        else:ws=range(r[5],r[6])
        for d in range(u,v):
            for w in ws:
                if (d,w) in active:active[d,w]|=mask
    failed={}
    for (d,w),m in active.items():
        missed=m^target
        if name in fixed and w==1:missed &=~((1<<(fixed[name][3]-base))-1)
        if missed:failed.setdefault((d,missed),[]).append(w)
    gaps={}
    for (d,bits),ws in failed.items():
        for wr in runs(ws):gaps.setdefault((wr,bits),[]).append(d)
    ans=[]
    for ((a,b),bits),ds in gaps.items():
        agaps=list(runs(i for i in range(base,last) if bits>>(i-base)&1))
        for lo,hi in runs(ds):ans.append((lo,hi,a,b,agaps))
    return sorted(ans)

checks=[('spec',spectral),('price',algebra),('space',replay)]
def ledger(k):
    src=Path(__file__).with_name('checks30_'+k+'.jsonl')
    done={}
    for l in src.read_text(encoding="ascii").splitlines():
        h,ok,u,z,t=json.loads(l)
        if ok:done[h]=z
    return done
def run(name,src,cached=False,scan=False):
    rows=tables([src])
    missing=cover(name,rows)
    if scan:
        print(name,len(rows),'missing',missing,flush=True)
        for k,_ in checks:
            done=ledger(k)
            print(k,'pending',sum(tag(r) not in done for r in rows))
        return
    need(rows and not missing,missing)
    print(name,len(rows),hashlib.sha256(Path(src).read_bytes()).hexdigest(),flush=True)
    info={}
    for k,f in checks:
        done=ledger(k) if cached else {}
        vals=[]
        for r in rows:
            v=done[tag(r)] if cached else f(r)
            need(v,(k,r[:5]))
            vals.append(v)
        info[k]=vals
        print(k,'passed',len(vals),flush=True)
    print('minimum D lower bound',min(Q(a[1]) for a in info['price']),
          'new coefficients',sum(a[2] for a in info['price']),'spatial leaves',sum(info['space']),flush=True)

if __name__=='__main__':
    need(__debug__,"assertions required")
    files={'direct':P/'Direct.json','mid':A/'table30.json','high':B/'Table30High.json'}
    if (P/"Whole.json").exists():files["whole"]=P/"Whole.json"
    if (P/"M38.json").exists():files["m38"]=P/"M38.json"
    if (P/"M374.json").exists():files["m374"]=P/"M374.json"
    if not files["direct"].exists():files.pop("direct")
    scan='--scan' in sys.argv
    if scan and not files['high'].exists():files['high']='high'
    chosen=[x for x in sys.argv[1:] if x not in ("--ledger","--scan")] or ["mid","high","whole"]
    need(all(n in files for n in chosen),"unknown or absent table")
    for x in chosen:run(x,files[x],'--ledger' in sys.argv,scan)




