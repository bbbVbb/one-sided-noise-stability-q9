"""Read-only replay of high first-level mass, order nine stationary case."""
from fractions import Fraction
from itertools import pairwise
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
def need(c,*args):
    if not c:raise ValueError(*args)
def gaps(rows):
    # For each strip [dl,du]*[650,u], check the complete interval a=[4200,9450].
    # Every accepted row within that strip encloses the entire required mass interval.
    out=[]
    for lo,hi,u in [(300,325,704),(325,350,688)]:
        cuts=sorted({lo,hi}|{d for r in rows for d in r[:2] if lo<d<hi})
        for dl,du in pairwise(cuts):
            end=4200
            for x,y in sorted((r[2],r[3]) for r in rows if r[0]<=dl and du<=r[1] and r[5]<=650 and r[6]>=u):
                if end<x:out.append((dl,du,end,x,u))
                end=max(end,y)
            if end<9450:out.append((dl,du,end,9450,u))
    return out
def main():
    need(__debug__,'Run with assertions enabled')
    sys.path.insert(0,str(here.parent/'nearjoint'))
    import verify40 as v
    rows=json.loads((here/'Table30High.json').read_text(encoding='utf-8'))
    need(Fraction(45,64)<Fraction(704,1000))
    need(Fraction(6875,10000)<Fraction(688,1000))
    need(rows and not gaps(rows),gaps(rows))
    total=0
    for row in rows:
        l,h,x,y,g,L,U,mode,w,z=row
        need(300<=l<h<=350 and 4200<=x<y<=9450 and mode==1)
        need(L==650 and U in (688,704))
        count=v.check(row)
        need(count>0)
        print(l,h,x,y,g,L,U,mode,count,flush=True)
        total+=count
    print('PASS',len(rows),'rows',total,'spatial leaves',flush=True)
if __name__=='__main__':main()

