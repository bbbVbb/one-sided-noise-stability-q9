"""Exact check with span9/HighL for m <= .30, W in [.52,.61], a in [.85,.88]."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
s9=here.parent.parent/'span9'
sys.path.insert(0,str(s9))
import verify4,Lcheck
from Lcheck import bridge,table,F
from NT import rows
if not __debug__:raise RuntimeError("Disable -O")
def run(spatial):
    assert (Lcheck.wl,Lcheck.wh)==(F('.52'),F('.61'))
    pts=[]
    v,l=verify4.here,Lcheck.here
    try:
        verify4.here=Lcheck.here=here
        for r in rows:
            p=table(*r,spatial)
            pts.append(p)
            assert p[1]>0 and p[2]>F('.01')
    finally:
        verify4.here,Lcheck.here=v,l
    assert pts[0][0]==F('.85') and pts[-1][0]==F('.88')
    for l,r in zip(pts,pts[1:]):
        lb=bridge(l,r,goal=F('.01'),steps=192)
        print('bridge',l[0],r[0],'>=',float(lb),flush=True)
        assert lb>0
    print("PASS strict spatial endpoints, W and a" if spatial else "PASS W and a assuming spatial bounds")
if __name__=='__main__':run('--space' in sys.argv)
