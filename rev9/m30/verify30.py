"""Run with python -B verify30.py, assuming NumPy is installed."""
from pathlib import Path
import json,sys
if not __debug__: raise SystemExit("Assertions must be enabled.")
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent.parent/'nearjoint'))
import verify40 as kernel

def interval_union(pairs):
    out=[]
    for x,y in sorted(pairs):
        if not out or x>out[-1][1]:
            out.append([x,y])
        else:
            out[-1][1]=max(out[-1][1],y)
    return out

def cover(rows):
    def slices(k):
        cuts=sorted({e for row in rows for e in row[k:k+2]})
        return list(zip(cuts,cuts[1:]))
    total=[]
    for d,e in slices(0):
        for L,U in slices(5):
            pairs=[(r[2],r[3]) for r in rows if r[0]<=d and r[1]>=e and r[5]<=L and r[6]>=U]
            total.append([d,e,L,U,interval_union(pairs)])
    return total

def verify(row):
    l,h,x,y,g,L,U,mode,w,v=row
    assert 300<=l<h<=350 and 4200<=x<y<=9450 and 520<=L<U<=650
    assert mode==1 and min(w[85],v[85])>=0 and (1000-2*l)**2<1000*L
    return kernel.check(row)

if __name__=='__main__':
    rows=json.loads((HERE/'table30.json').read_text())
    assert rows
    n=0
    for i,row in enumerate(rows):
        j=verify(row)
        n+=j
        print(i+1,row[:8],j,flush=True)
    out=cover(rows)
    assert min(row[0] for row in rows)==300 and max(row[1] for row in rows)==350
    assert min(row[5] for row in rows)==520 and max(row[6] for row in rows)==650
    assert out and all(b[-1]==[[4200,9450]] for b in out)
    assert out==json.loads((HERE/'cover30.json').read_text())
    print('checked',len(rows),'rows',n,'leaves')
    for entry in out:print(*entry)
