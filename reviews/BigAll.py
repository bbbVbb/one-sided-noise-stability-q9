from pathlib import Path
from fractions import Fraction as Q
from collections import deque
import sys, json, inspect, math, time, numpy as np
if not __debug__: raise RuntimeError("Assertions required")
root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root/'nearjoint'))
import verify9, verify55, verify50, verify40

def pyarr(x):
    a = np.array(x, dtype=object)
    assert all(type(i) is int for i in a.flat)
    return a

def pair(mod, number, row):
    records = deque()
    peaks = {}
    size = 0
    def watch(tag, a):
        nonlocal size
        if not exact:
            assert a.dtype == np.int64
            records.append((tag, a.copy()))
            size += a.size
            return
        assert a.dtype == object and all(type(i) is int for i in a.flat)
        name, b = records.popleft()
        assert name == tag and a.shape == b.shape and np.array_equal(a,b), (number,tag)
        peaks[tag] = max(peaks.get(tag,0), -int(b.min()), int(b.max()))
    def build(exact):
        g = dict(vars(mod), watch=watch, isqrt=np.frompyfunc(math.isqrt,1,1))
        if exact:
            g['arr'] = pyarr
            for fn in ('powers','setup','block','dots'):
                exec(inspect.getsource(getattr(mod,fn)),g)
            if mod is not verify9:
                exec(inspect.getsource(mod.tailparams),g)
        if mod is not verify9:
            src = inspect.getsource(mod.quartic)
            if exact:
                src = src.replace('np.sqrt(np.maximum(0,disc)).astype(np.int64)',
                                  'isqrt(np.maximum(0,disc))')
            src = src.replace('  valid=',"""  watch('disc',disc)
  watch('z',z)
  watch('U',U)
  watch('V',V)
  watch('B',B)
  valid=""")
            exec(src,g)
        src = inspect.getsource(mod.spatial)
        src = src.replace('    yes=',"""    watch('M',M)
    watch('slack',slack)
    yes=""")
        exec(src,g)
        return g['spatial']
    l,h,x,y,d,*rest,w,v = row
    args = (x,y,tuple(w),tuple(v),Q(d,1000))
    if len(w)==115:
        L,U,mode = rest
        args += (mod.constants(Q(l,1000),Q(h,1000),Q(L,1000),Q(U,1000),mode)[1],)
    def run(f):
        if len(w)!=96:
            return f(*args)
        orig = verify55.spatial
        try:
            verify55.spatial = f
            return verify50.space(*args)
        finally:
            verify55.spatial = orig
    exact = False
    original = run(mod.spatial)
    assert original[0] and run(build(False)) == original
    exact = True
    assert run(build(True)) == original and not records
    return original[1],size,peaks

jobs = {'9':'nearjoint/table9','55':'nearjoint/table55','50':'nearjoint/table50','40':'nearjoint/table40','30':'rev9/m30/table30','H':'dual/Table30High','B':'rev9/Band','W':'rev9/band40/Whole'}
expected = {'9':(74,10911),'55':(49,7646),'50':(33,7058),'40':(49,8555),'30':(133,27827),'H':(85,18790),'B':(7,1053),'W':(13,2047)}
def check(task):
    k,i,row=task
    mod = verify9 if len(row[-1])==71 else verify40 if len(row[-1])==115 else verify55
    n,c,p=pair(mod,i,row)
    assert c>0 and 'M' in p and (mod==verify9 or 'disc' in p)
    return k,i,n,c,p
def tasks():
    for k in ('H','40','30','W','55','50','9','B'):
        rows=json.loads((root/(jobs[k]+'.json')).read_bytes())
        assert len(rows)==expected[k][0]
        for i,row in enumerate(rows,1):
            yield k,i,row
if __name__=='__main__':
    import multiprocessing as mp
    nt=0
    ns=0
    ct={k:0 for k in jobs}
    done=set()
    with mp.Pool(int(sys.argv[1]) if len(sys.argv)>1 else 4) as pool:
        for k,i,n,c,p in pool.imap_unordered(check,tasks(),chunksize=1):
            assert (k,i) not in done
            done.add((k,i))
            print('PASS',k,i,n,c,p,flush=True)
            nt+=n;ns+=c;ct[k]+=n
    assert len(done)==443 and all(ct[k]==v[1] for k,v in expected.items())
    print('PASS all',len(done),nt,ns,ct,flush=True)

