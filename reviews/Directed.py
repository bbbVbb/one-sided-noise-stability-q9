"""Check the high-correlation endpoint tests with a separate interval backend."""
from pathlib import Path
from fractions import Fraction as Q
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor
import ast, hashlib, json, math, subprocess, sys

src=Path(sys.argv[1]).resolve()
if not __debug__: raise RuntimeError("Enable assertions")
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def backend(p,kind):
    skew=kind=="SkewSpace.js"
    ref=("d370bd8f8792cdcb5197b114e759e0126782fc7e4eda0d58870c7aed2e7f6f8d" if skew
         else "d20bb284a00d72c567aa4d3b50677045d63b705874beabaadd0b7e903037fe08")
    orig=(p/kind).read_text(encoding="utf8")
    assert digest(p/kind)==ref or hashlib.sha256(orig.encode("utf8")).hexdigest()==ref
    head=orig[:orig.index("class Ball")]
    tail=orig[orig.index("function strictCore()"):]
    code=head+Path(__file__).with_name("directed.js").read_text(encoding="utf8")+tail
    def patch(a,b):
        nonlocal code
        assert code.count(a)==1
        code=code.replace(a,b)
    patch("for(let i of [0,1,4]){","for(let i of [0,1,4,10]){")
    patch("const certify=strictCore();","labs.push({...labs[1],u:-1,gamma:-labs[1].gamma}); const certify=strictCore();")
    patch("gs.push(R/1e9);","console.log('ROW',j,"+("P.toString()" if skew else "0")+",A.toString(),B.toString(),R,U); gs.push(R/1e9);")
    patch("function need(t)","console.log('CE',Ce); function need(t)")
    return code

def collect(tmp):
    jobs={}
    for tag,f in (("K","span9/KT.py"),("L","span9/LT.py"),("N","low/m10/NT.py"),("S","flipplus/S85.json")):
        p=src/f
        text=p.read_text(encoding="utf8")
        rows=json.loads(text) if tag=="S" else ast.literal_eval(text.partition("=")[2])
        for row in rows:
            if tag=="S": key,b,sha=row; B=b
            elif tag=="K": ix,b,B,sha=row;key=f"K_{ix}_300_610_677"
            else: ix,key,b,B,sha=row
            path=p.parent/(key+".json")
            assert digest(path)==sha
            raw=path.read_bytes()
            db=json.loads(raw)
            assert db["m"]==300 and all(type(x)==int and abs(x)<2**53 for x in db["multipliers"].values())
            (tmp/path.name).write_bytes(raw)
            js="SkewSpace.js" if tag=="S" else "FourSpace.js"
            (tmp/js).write_text(backend(p.parent,js),encoding="utf8")
            for k,v in ((db["w"],b),(db["wh"],B)):
                t=Q(v)*10**8
                assert t.denominator==1 and t>0
                inp=f"{int(t)//10**8}.{int(t)%10**8:08d}"
                args=(js,key,inp,str(db["bound4"]),str(k),sha)
                assert (key,k) not in jobs or jobs[key,k]==args
                jobs[key,k]=args
    assert len(jobs)==70
    return sorted(jobs.values())

def run(tmp,args):
    js,key,threshold,b4,w,sha=args
    r=subprocess.run(["node","--single-threaded","--single-threaded-gc",*args[:-1]],cwd=tmp,capture_output=True,text=True,check=True)
    text=r.stdout.splitlines()
    assert "hash "+sha in text[0] and text[-1].startswith("PASS "+key+" bound ")
    db=json.loads((tmp/(key+".json")).read_bytes())
    a=Q(db["a"],1000); s=1-a*a; M=Q(3,10); W=Q(db["w"],1000)
    H=Q(db.get("bound3",0),10**6); F=Q(db["bound4"],10**6)
    assert F>=3+max(0,4/s-6)*M*M/W
    if js=="SkewSpace.js": assert H>=0 and H*H*s*W>=4*a*a*M*M
    ce=next(Q(x.split()[1]) for x in text if x.startswith("CE "))
    assert ce*s*sum(a**(2*j)/(2*j+1) for j in range(64))>=2
    rows=[list(map(int,x.split()[1:])) for x in text if x.startswith("ROW ")]
    assert [x[0] for x in rows]==list(range(1,129))
    for j,pi,qi,di,ri,ui in rows:
        p,q,d=(Q(z,10**6) for z in (pi,qi,di))
        assert p>=0 and q>0 and d>0 and (js=="SkewSpace.js" or p==0)
        beta=Q(j*j,32768)
        sig=F-1+p*p+2*p*H
        assert ri==math.ceil(10**9*(1+q*q+d*(Q(1,2)-beta))/(2*q+p))
        assert ui==math.ceil(10**9*(sig/d+d*beta*beta)/(2*q+p))
    orbits={int(x.split()[1]):int(x.split()[3]) for x in text if x.startswith("Orbit ")}
    assert set(orbits)=={0,1,4,10} and sum(orbits.values())==int(text[-1].split()[-1])
    return key,w,threshold,sum(orbits.values())

with TemporaryDirectory() as tmp:
    root=Path(tmp)
    jobs=collect(root)
    total=0
    with ThreadPoolExecutor(max_workers=3) as pool:
        for key,w,target,n in pool.map(lambda args:run(root,args),jobs):
            total+=n
            print("PASS",key,"W",w,"target",target,"leaves",n,flush=True)
    print("PASS",len(jobs),"endpoint tests,",total,"leaves")
