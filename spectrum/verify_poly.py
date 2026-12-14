"""Single-process exact replay for polynomial spatial certificates.

With no file argument, scan ../lead/polydata recursively. Optional --margin
must be a rational string. --beta, if present, also computes the certified
loss on transfer to the exact 128 Delta_beta comparison.
"""
import json, argparse
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from time import perf_counter
from math import comb
from verify_gram import gram,bern,powers
from verify_outer import unique,need,TOP
from lead import PolySpace
from spectrum import power,power_alt,approx

def verify(t,margin=F(1,5000),beta=None,splits=6):
    need(type(margin) in (F,int) and margin>0,"rational positive margin")
    need(type(splits) is int and 0<=splits<=12,"splits")
    power.check_table(t)
    for end in ("left","right"):
        if t[end][30]:
            need(t["mh"]<=5000 or t["mh"]**2<=10000*t["wl"],"LD row")
    value=power.upper(t)
    info={}
    need(power_alt.accepts(t,value,info),"independent spectral cap")
    opts=PolySpace.bern,PolySpace.powers,PolySpace.quartic
    try:
        PolySpace.bern,PolySpace.powers,PolySpace.quartic=bern,powers,gram
        leaves,depth,parts=PolySpace.audit(t,value+margin,splits=splits)
    finally:
        PolySpace.bern,PolySpace.powers,PolySpace.quartic=opts
    need(leaves>=parts>0,"no spatial leaves")
    result=dict(spectral=str(value),spatial=str(value+margin),margin=str(margin),
                leaves=leaves,depth=depth,parts=parts,alt_nodes=info["nodes"],
                lambda32=[t[end][32] for end in ("left","right")])
    if beta is not None:
        penalty=approx.allowance(t,beta)
        result.update(beta=str(beta),transfer=str(penalty),true_margin=str(margin-penalty))
    return result

def run(args):
    if args.smoke:
        need(not args.paths and args.beta is None,"smoke uses an internal order-nine table")
        src=TOP/"outskirts"/"anchors"/"3350"/"3350_5000_6000_6900_7150_750_0_1.json"
        tab=json.loads(src.read_bytes(),object_pairs_hook=unique)
        # This anchor has lambda32 zero at both endpoints.
        tab["poly"]=[10**10*comb(9,j) for j in range(10)]
        print("SMOKE",verify(tab,args.margin,splits=args.splits))
        return
    paths=[]
    for p in (args.paths or [TOP/"lead"/"polydata"]):
        paths.extend(sorted(p.rglob("*.json")) if p.is_dir() else [p])
    need(paths,"no files")
    results=[]
    errors=[]
    for src in paths:
        start=perf_counter()
        try:
            raw=src.read_bytes()
            tab=json.loads(raw,object_pairs_hook=unique)
            result=verify(tab,args.margin,args.beta,args.splits)
            results.append(result)
            print("PASS",src.name,sha256(raw).hexdigest(),json.dumps(result,sort_keys=True),
                  round(perf_counter()-start,3),flush=True)
        except Exception as exc:
            errors.append(src.name)
            print("FAIL",src.name,repr(exc)[:300],flush=True)
    need(not errors,errors)
    print("TOTAL",len(results),"leaves",sum(r["leaves"] for r in results),
          "depth",max(r["depth"] for r in results),"parts",sum(r["parts"] for r in results),
          "alt_nodes",sum(r["alt_nodes"] for r in results),"margin",args.margin)
    if args.beta is not None:
        worst=min(F(r["true_margin"]) for r in results)
        print("TRUE exponent",args.beta,"lower margin on D - c Dprime",worst)
        need(worst>0,"positive real-power transfer not proved")

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("paths",type=Path,nargs="*")
    parser.add_argument("--margin",type=F,default=F(1,5000))
    parser.add_argument("--splits",type=int,default=6)
    parser.add_argument("--beta",type=F)
    parser.add_argument("--smoke",action="store_true")
    run(parser.parse_args())
