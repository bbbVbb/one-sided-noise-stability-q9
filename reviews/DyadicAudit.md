# K、L、N、S 端点整数区间核反向复核

## 结论与范围

本轮未发现阻碍将这组空间证书交付审查的问题。用独立的 $2^{-96}$ 整数区间核重算全部 70 个不同端点，均通过。每棵树的叶数分别与 `logs/dyadic.log` 相同，共 208853 个叶盒。空间门槛是尚未扣余谱的 $\Phi$ 下界，不单独给出整段 $D_9$ 的符号。本轮复用原空间多项式、支撑线生成公式、启发式选支及遍历框架，对它们的调用条件作了核对，未独立重建全部数学推导、余谱或跨中心转移。

|表组|去重后端点|叶盒|$1000 W$ 的两端|
|---|---:|---:|---|
|K|16|15793|610、677|
|L|30|113231|520、610|
|N|12|47952|520、610|
|S|12|31877|610、677|

按 `KT.py`、`LT.py`、`NT.py` 和 `S85.json` 独立读取，36 份 JSON 中 35 份哈希不同。N 与 L 两份 `M_880_300_520_610` 字节相同，表中计入 L。S 调用的末中心为 K 首表，已计入 K。逐一核对代码哈希、JSON 哈希、中心、$m$ 上限、$W$ 两端、门槛值以及三四阶矩条件。原交接 `verify4.check` 与 `verifyskew.check` 对每个端点以相同参数调用相应空间程序。`Dyadic.py` 在标准输入模式运行 Node，实际参数仍是表名、十进制门槛、整数 `bound4`、整数 $1000W$。本轮交叉检查还把日志中的表名、端点、哈希及门槛作集合等值与唯一性核验。门槛范围为 $.15$ 至 $3.7$。循环次序不影响比较。

审查时的 SHA256 如下。日志含并发输出顺序，重跑时应按键比较。

```text
7403d750dc38d54811699770aff1b2cceb9bb2af91cc8e55bfef8ad4f89b8189  reviews/Dyadic.py
f96bd6e0e4be9bc2083475bc81a0afe1c69de4909ec7ba8c176b189f82b8d81c  reviews/Dyadic.cjs
8874d68543b73e0fce220daecadb085f1a613c6b0b40293812628f0e62f34765  logs/dyadic.log
```

## 80 位核逐项检查

1. `nc` 接收确切 binary64 选择，包括自由参数、标签及盒几何。乘 $2^{80}$ 是二进制移位，有限结果无精度损失，若溢出则转换为 BigInt 时抛出。再分别下取整与上取整。因此即使自由参数不是 $2^{-80}$ 格点也被覆盖。`.x` 只用于保留这些精确选择或比较范围。层深至多 36，盒中心、半宽及顶点的加减精确。
2. `dc` 的输入是已知十亿分数。表中乘子分子绝对值最大 4137875903514，切点与梯度阈值由十进键确定，表参以千分数给出，传入门槛可写成亿分数。支撑线与熵系数用整数上取整。对绝对值小于 $2^{50}$ 的整数分子，先正确舍入为商再乘 $10^9$，两次相对误差造成的总偏差至多 $2^{50}(2^{-52}+2^{-106})<1/2$。零值直接成立。`dc` 另核对范围及反向除法。交叉核直接按 Python 有理数建字典，单独以 64 项有理和上取整熵系数。支持线的斜率、负斜率及截距则从原整数直接登记，逐项检查回转与冲突。
3. 正分母下，`downq` 在负分子时取绝对值商的上整再取负。乘法按两区间符号选定四角中最小与最大积，BigInt 的算术右移向负无穷取整，负数同样有效。上整用负的下整。除法要求分母下端严格正，分子下端若非负取较大分母，否则取较小分母，上端反向。`po` 只用于正整数次幂。`branchMax` 保留上端较大的区间，其下端不超过所选量的真值，因而仍不超过两个真值的最大者。独立四角式另测 190 个带符号区间的 36100 组乘法、8550 组合法除法、全部区间的 `up/dn`，均通过。
4. `up` 每步以 $-\lfloor-z/256\rfloor$ 代替整数 $z$ 并将尺度乘 256，保持上包。最终整数绝对值至多 $2^{50}$，指数在 $[-80,176]$，转换精确。`dn` 由取负得到。`up(delta)` 判断可能活动的折点，不会漏掉。`K` 由严格核交叉相乘检验。权重与混合系数在盒内固定，除法分母下端检验为正。
5. 熵分支中 $x=1-\epsilon h\ge0$，因顶点在 $[-1,1]$ 且 $h$ 是其凸组合。上端等于零即 $x=0$，可按连续延拓取零。正上端被限制在 $.26$ 以下，$x^2\log(2/x)$ 在此范围递增且凸。倍增至 $y\in[1/2,1)$ 及 $1-y$ 均精确，级数截尾余量以 $(1-y)^{20}/(20y)$ 上包。交叉核保留原程序的正上端处理，额外用整数反查转换的上包方向，未用 80 位核的零点特判。
6. `v.l >> 56n` 正是下端乘 $2^{24}$ 再向下取整，转为 Number 后必须绝对值小于 $2^{51}$，因此二分求和及半整数下取整均准确。`itst` 是两半轴的四次 Bernstein 下界递推。只有两个符号和所有 16 个角点通过才接收，快速预判不能直接接受盒子。
7. 两套程序均为哑位情形，真实参数满足每对切片值相等，标签只有 $(+,+),(+,-),(-,-)$ 三种无序代表，对应索引 0、1、4。翻转尾点对调可由同时翻转奇变量及 $Z$ 吸收。每次只在一对切片上保留孩子 0、3，它们覆盖该对的完整对角线。真实 $Q=0$，配方只消去两项 $P$。缓存不跨盒复用权重。每个代表单独验证二叉树叶数关系并在超深时抛错。这个约简依赖哑位，不能直接推广到任意四元组。

## 96 位交叉复算程序

在 Proof9 根目录以启用断言的 Python 执行下段，Node 在 PATH，使用 Python 3.12.14、Node v24.22.3 通过。程序不导入 `Dyadic.py` 或 `Dyadic.cjs`，不改写原文件。乘除取全部端点极值，负商以回乘比较处理，最大值分别作用于两个端点，网格转换另行实现。每棵树核对叶数，最后打印 `PASS 208853`。只引入 Python 和 Node 标准库。

```python
import json,subprocess,hashlib,ast,concurrent.futures
from pathlib import Path
from fractions import Fraction as F
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
jobs={}
for f,l in [('span9','KT.py'),('span9','LT.py'),('low/m10','NT.py'),('flipplus','S85.json')]:
 p=Path(f,l)
 rows=json.loads(p.read_bytes()) if l.endswith('json') else ast.literal_eval(p.read_text().split('=',1)[1])
 for row in rows:
  if l=='KT.py':a,b,c,sha=row;name=f'K_{a}_300_610_677'
  elif l=='S85.json':name,b,sha=row;c=b;a=int(name.split('_')[1])
  else:a,name,b,c,sha=row
  path=Path(f,name+'.json'); assert digest(path)==sha
  sk=l=='S85.json'
  js=Path(f,'SkewSpace.js' if sk else 'FourSpace.js')
  assert digest(js)==('d370bd8f8792cdcb5197b114e759e0126782fc7e4eda0d58870c7aed2e7f6f8d' if sk else 'd20bb284a00d72c567aa4d3b50677045d63b705874beabaadd0b7e903037fe08')
  o=json.loads(path.read_bytes());w1,w2=(610,677) if l in ('KT.py','S85.json') else (520,610)
  assert (o['a'],o['m'],o['w'],o['wh'])==(a,300,w1,w2) and o['dummy']
  s=1-F(a,1000)**2
  assert F(o['bound4'],10**6)>=3+(4/s-6)*F(90,w1)
  if sk:assert F(o['bound3'],10**6)**2>=4*(1-s)*F(90,w1)/s
  for w,t in zip((w1,w2),(b,c)):
   arg=js.read_text(encoding='utf-8-sig'),name,w,F(t),sha,o
   assert jobs.setdefault((name,w),arg)==arg
log={}
for line in Path('logs/dyadic.log').read_text().splitlines()[:-1]:
 _,name,t,w,sha,n=line.split()
 assert (F(t),sha)==jobs[name,int(w)][3:5]
 assert (name,int(w)) not in log
 log[name,int(w)]=int(n)
assert set(log)==set(jobs) and len(jobs)==70
print('logs',len(log),sum(log.values()),flush=True)
code="""
const SCALE=1n<<96n;
function iq(num,den){let q=num/den;return q*den>num?q-1n:q}
function pack(l,h,x){if(!(l<=h)) throw Error("bounds");return {l,h,x}}
function nc(x){let y=x*2**96;return pack(BigInt(Math.floor(y)),BigInt(Math.ceil(y)),x)}
function dc(x){let t=DecimalList.get(x);if(t===undefined) throw Error('decimal unknown '+x);let n=BigInt(t)*SCALE;return pack(iq(n,10n**9n),-iq(-n,10n**9n))}
function ad(a,b){return pack(a.l+b.l,a.h+b.h)}
function su(a,b){return pack(a.l-b.h,a.h-b.l)}
const mn=(x,y)=>x<y?x:y,mx=(x,y)=>x>y?x:y;
function mu(a,b){let x=a.l*b.l,y=a.l*b.h,z=a.h*b.l,t=a.h*b.h;return pack(mn(mn(x,y),mn(z,t))>>96n,(mx(mx(x,y),mx(z,t))+SCALE-1n)>>96n)}
function dv(a,b){need(b.l>0n);let x=a.l*SCALE,y=-a.h*SCALE;return pack(mn(iq(x,b.l),iq(x,b.h)),-mn(iq(y,b.l),iq(y,b.h)))}
function ng(a){return pack(-a.h,-a.l)}
function ab(a){return branchMax(a,ng(a))}
function rp(a){return branchMax(a,nc(0))}
function branchMax(a,b){return pack(mx(a.l,b.l),mx(a.h,b.h))}
function po(a,k){need(k>0);let r=nc(1);for(let i=1;i<=k;i++)r=mu(r,a);return r}
function up(a){let k=Number(a.h)/2**96;let u=k+(1+Math.abs(k))*1e-15;need(nc(u).l>=a.h);return u}
function dn(a){return -up(ng(a))}
"""
def replay(arg):
 raw,name,w,t,sha,o=arg
 s=set([F('.2'),F('.4'),F('.04'),F('.16'),F('.693147181'),F(1),F(0),t]+[F(k,1000) for k in (o['a'],o['m'],o['w'],o['wh'])])
 for k,v in o['multipliers'].items():
  assert type(v)==int and abs(v)<2**50
  s.add(F(v,10**9))
  if k.startswith('cut'):s.add(F(k[3:]))
  elif k.startswith('grad'):s.add(F(k.split(',')[1]))
 u=F(o['a'],1000)**2;ce=2/((1-u)*sum(u**j/(2*j+1) for j in range(64)))
 s.add(F(-(-ce*10**9//1),10**9))
 assert all((z*10**9).denominator==1 for z in s)
 src='const DecimalList=new Map('+json.dumps([[float(z),int(z*10**9)] for z in s])+');\n'
 src+=raw[:raw.index('class Ball {')]+code+raw[raw.index('function strictCore(){'):]
 src=src.replace('gs.push(R/1e9);','for(let t of [R,-R,R+U]){need(Number.isSafeInteger(t)&&Math.abs(t)<2**50);let x=t/1e9;need(Math.round(x*1e9)===t);if(DecimalList.has(x))need(DecimalList.get(x)===t);DecimalList.set(x,t)} gs.push(R/1e9);')
 src=src.replace('let t=Math.floor(dn(v)*16777216);','let t=Number(iq(v.l,1n<<72n));')
 p=subprocess.run(['node','--single-threaded','--single-threaded-gc','-',name,str(float(t)),str(o['bound4']),str(w)],input=src,text=True,capture_output=True,cwd='flipplus' if name.startswith('skew') else 'span9' if name.startswith(('K_', 'L_', 'M_')) else 'low/m10')
 if p.returncode:raise RuntimeError(name,w,p.stdout,p.stderr[-1200:])
 n=int(p.stdout.split()[-1]);assert n==log[name,w],(name,w,n,log[name,w])
 print(name,w,n,flush=True)
 return n
with concurrent.futures.ThreadPoolExecutor(10) as pool:
 print('PASS',sum(pool.map(replay,sorted(jobs.values(),key=lambda x:-log[x[1],x[2]]))))
```

