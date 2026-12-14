from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
import sys,json
import path,direct

def check(file):
    body=file.read_bytes()
    t=json.loads(body)
    V=F(t["w"],1000)-F(t["m"],1000)**2
    result=[]
    for x in [V,(V+1)/2]:
        u=path.upper(t,x)
        if not direct.accepts(t,x,u):
            raise ArithmeticError((file.name,x,u))
        result.append(u*10**12)
    if result[0]>result[1]:
        raise ArithmeticError(("unexpected decrease",file.name,result))
    print(file.name,*result,sha256(body).hexdigest(),flush=True)

if __name__=="__main__":
    files=list(map(Path,sys.argv[1:])) or sorted((Path(__file__).resolve().parent.parent/"flipplus").glob("[0-9]*_*.json"))
    if not files:
        raise ValueError("no files")
    for f in files:
        check(f)
    print("PASS",len(files),"tables",2*len(files),"caps")
