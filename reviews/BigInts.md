# 九阶两片空间核的整数范围复核

2026 年 12 月 15 日，内部复核。下面的手工界针对启用断言的当前三个空间核，并覆盖它们在六组表中的调用。另用 Python 大整数重跑 18 个完整参数盒，核对成功叶片和中间量。两个检查均未发现有符号 64 位溢出。抽检共覆盖 **2,959** 个成功叶片，比较 **216,497,600** 个整数位置，包含细分前被拒绝的空间矩形。

## 调用路径及结果

每组取三行，按 JSON 文件顺序从 1 开始计数。抽样兼顾大乘子、高相关、小配方分母及不同模式。每组的第一行号对应全表某一最大绝对值乘子，9 取全向量，其余只比较下标从 71 开始的扩展乘子。其余两行包含最高、最低相关端点。

|表|实际空间核|行号|逐行成功叶片数|对比整数位置总数|
|---|---|---|---|---:|
|`nearjoint/table9.json`|`verify9`|20、74、24|161、132、127|5,033,600|
|`nearjoint/table55.json`|`verify55`|15、49、1|173、130、157|37,440,000|
|`nearjoint/table50.json`|`verify55`|6、33、1|190、151、178|43,848,000|
|`nearjoint/table40.json`|`verify40`|7、32、44|221、123、166|44,496,000|
|`rev9/m30/table30.json`|`verify40`|61、43、1|178、124、203|38,160,000|
|`dual/Table30High.json`|`verify40`|5、74、1|232、112、201|47,520,000|

50 先按其原始 `space` 合并乘子，再交给 55。两类 30 以各行的质量上下界和模式 1 调用 40 的 `constants` 与 `spatial`。所抽 40 同时包含模式 0 和 2。未把表的模式转换为其他模式。

每盒先不加记录运行原空间核，再用同一源码在内存中加入记录点，最后把数组构造换成 `dtype=object`，平方根候选换成逐元 `math.isqrt`，再次整盒运行。三次均要求成功且叶数相同。后两次逐批、逐标签、逐元比较 `M` 和 `slack`。四次式核还比较两组奇次系数选择各自的 `disc,z,U,V,B`，其中 `B` 和 `U` 在截断前记录。输入数组和各大整数记录点的元素均断言 `type(i) is int`，避免混入仍会溢出的 NumPy 定宽整数。抽检中观测到的最大判别式绝对值为 **3,159,573,339,580,713**。`table30.json` 第 43 行遇到无效 Gram 候选，记录到的最大绝对余量为 1,000,000,000,146,011。这里含拒绝标记，不能解释为已接受叶片的余量。

此法复用空间公式，检验的是整数实现及平方根候选对结果的影响。没有独立重建数学公式，没有把所有盒改用大整数重跑，也没有在本次抽检中复算谱、价格、覆盖和驻点论证。平方根向下取整与浮点候选偶尔可能相差一格。若其他平台产生此差异，应分别核查两个候选的整数判据。

## 手工范围检查

以下用代码中的刻度。记 $S=2^{19}$。9 的 $(W,H)=(2^{21},2^{24})$，55 的 $(W,H)=(S,2^{24})$，40 的 $(W,H)=(2^{23},2^{25})$。计算初始有理数、整数取整和范围检查乘积使用 Python 任意精度。`mx` 在取相反数前转为 Python `int`。以下各界均包括后续调用者，前提是正常启用断言，按原入口传入所核验的参数且整数数组构造成功。

1. `dots` 中若两个数组的最大绝对值为 $X,Y$，每个点积有 $n$ 项，则任意顺序的部分和连同两个舍入修正都不超过 $n(X+1)(Y+1)<2^{62}$。`block` 第一次乘积连同修正不超过 $(1000H+1)(H+1)<2^{61}$。第二次点积由其独立的 $2^{62}$ 断言保护，单项仍按绝对值和计入。`line` 内两项在相加前各小于 $5000W$。
2. 拼接前各输入小于 $P=2500W$。锚点 $d=b/e$ 满足 $0\le b\le e\le1000$，故带权项除法前不超过 $1000P$。更新后的 `f` 至多 $4P$，`M` 至多 $11P$，两条一次系数各至多 $5P$。9 的每个平方小于 $9\cdot10^{18}<2^{63}$，分母大于 1000，故两个向上取整的被减量总和小于 $1.81\cdot10^{16}$。即使随后直接乘 8 并加两项各至多 $8P$ 的修正也安全。
3. 对两个四次式核，线性或二次多项式的累加连同修正不超过 $5(200W+1)(H+3)<2^{59}$，其中乘积 `xy` 的分子至多 $H^2$。配方前 `n,o`、`f,F`、`g,g+1` 的绝对值分别至多 $1500S,610S,200S$。55 的 `f+1` 也在该界内。单个平方、二倍乘积、平方加二倍乘积三类分子的绝对值均不超过
   $$
   \max(1500^2,2\cdot1500\cdot610,2\cdot1500\cdot200+610^2)S^2<2^{60}.
   $$
   分母大于 1000，依次加减两次不会溢出。
4. 令 $R=1200S$。判别式之前，`a,b,c,d,M` 绝对值均小于 $R$，故判别式及任意部分和的绝对值至多 $16R^2=6\,333\,186\,975\,989\,760\,000<2^{63}$。平方根只提议整数，`z` 再经 $R$ 界检查。进入阈值计算时 $a\ge1$。于是 $|U|\le3R+R^2/4+1$，$0\le V\le R^2+R$，`B` 取绝对值和上舍修正后的分子不超过 $2R^2+2R$。即使 `np.where` 同时求两支，平方前已将 `B` 截至 $2^{30}$ 且 `U` 提至至少 1。因此 `B*B+U-1` 安全，最终阈值至多 $R^2+R+2^{60}<2^{61}$，从 `M` 中减去它也安全。
5. 失败标记 $-10^{13}$ 或 $M-10^{15}$ 不可能被两项最多共 $5000W$ 的备选帽修正救回。初筛加法在上述界内，初筛通过后才用 `safe(sk,10000*W)` 再核一次并乘 8，后续两项修正各至多 $8P$。因此不能靠回绕把本应拒绝的矩形判为成功。

## 复现

在 Proof9 根目录将以下代码交给 `python -B -`，保留断言。复核环境为 CPython 3.12.14、NumPy 2.3.5。输出依次为表代号、行号、叶片数、比较整数位置数、各记录点的最大绝对值及秒数。脚本只在内存中注入记录并创建新的数组构造函数，源文件保持不变。

```python
from pathlib import Path
from fractions import Fraction as Q
from collections import deque
import sys, json, inspect, math, time, numpy as np
if not __debug__: raise RuntimeError("Assertions required")
root = Path.cwd()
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

jobs = {
    '9':(verify9,'nearjoint/table9',[20,74,24]),
    '55':(verify55,'nearjoint/table55',[15,49,1]),
    '50':(verify55,'nearjoint/table50',[6,33,1]),
    '40':(verify40,'nearjoint/table40',[7,32,44]),
    '30':(verify40,'rev9/m30/table30',[61,43,1]),
    'H':(verify40,'dual/Table30High',[5,74,1])
}
for key in sys.argv[1:] or jobs:
    mod,file,ids = jobs[key]
    data = json.loads((root/(file+'.json')).read_bytes())
    for num in ids:
        t=time.perf_counter()
        print(key,num,*pair(mod,num,data[num-1]),round(time.perf_counter()-t,2),flush=True)
```

