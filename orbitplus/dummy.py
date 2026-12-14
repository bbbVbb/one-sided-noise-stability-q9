"""Additional specialization only for a genuinely unused distinguished bit."""
from pathlib import Path
from fractions import Fraction as F
import path,direct

def dummy(file,wh):
    t=path.load(file)
    # V_j are identically zero. These keys are irrelevant for every j.
    tab=dict(t,m=0,multipliers={k:v for k,v in t["multipliers"].items()
                               if not k.startswith(("m2","m3"))})
    u=path.upper(tab,wh)
    if not direct.accepts(tab,wh,u):
        raise ArithmeticError(file)
    return u

if __name__=="__main__":
    for file in sorted((Path(__file__).resolve().parent.parent/"flipplus").glob("dummy_*.json")):
        wh=F(path.load(file)["w"],1000)
        print(file.name,wh,"cap * 10^12",dummy(file,wh)*10**12)
