"""Exact W transfer and Taylor interpolation, using rational moments."""
from pathlib import Path
from fractions import Fraction as F
import sys,json,hashlib
import verifyskew as v
import Kcheck as kc
from KT import rows as Krows
D=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError("No -O.")
def readpoint(name,b,digest,spatial=True):
    table,data=v.read(name)
    a,m,w,p=table
    assert w==F('.61') and data['wh']==677 and m==F('.3') and a==F(int(name.split('_')[1]),1000)
    z=v.check(name,b,b,spatial=spatial,digest=digest,details=True)
    return a,v.kappa(table),z
def run(points,spatial=True,left='.85',goal='.01'):
    pts=[readpoint(*row,spatial) for row in points]
    assert kc.wl==F('.61') and kc.wh==F('.677')
    pts.append(kc.table(*Krows[0],spatial))
    assert pts[0][0]<=F(left) and pts[-1][0]==F('.88')
    for l,r in zip(pts,pts[1:]):
        z=kc.bridge(l,r,F(goal))
        print('bridge',l[0],r[0],float(z),flush=True)
        assert z>0
    print('PASS' if spatial else 'CONDITIONAL',pts[0][0],pts[-1][0],goal,flush=True)
if __name__=='__main__':
    run(json.loads((D/'S85.json').read_text()),'--spectral-only' not in sys.argv)
