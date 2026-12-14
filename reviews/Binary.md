# 高相关四点空间验证器的二进制浮点反审

2026 年 12 月 15 日。审查范围为 K、L、N、S 四组表的空间入口、浮点到严格判据的各条路径、局部外包算术和空间分支的覆盖。未发现可使当前证书误通过的错误。下文的精确整数试验复核输入、支撑线和基本运算。整体舍入的依据是逐次运算的界，不能用抽样代替。这里没有重跑全部空间树，也未独立证明所调用的谱、偏置引理和参数转移。

两份 FourSpace.js 的 SHA256 均为 D20BB284A00D72C567AA4D3B50677045D63B705874BEABAADD0B7E903037FE08。SkewSpace.js 为 D370BD8F8792CDCB5197B114E759E0126782FC7E4EDA0D58870C7AED2E7F6F8D。两种核从 slope 起逐字相同，在支撑线构造前也相同。下文行号按 [FourSpace.js](../span9/FourSpace.js)。

## 1. 舍入预算

取 $u=2^{-53},\,\eta=2^{-1074}$。假设基本四则按 binary64 就近舍入并保留次正规数。对无溢出的实算结果 $z$，记浮点结果为 $x$，则
$$
|x-z|\le u|z|+\eta,\qquad |x-z|\le 2u|x|+2\eta .
$$
只跟踪获准通过的路径。pub 入口排除 NaN、非有限值及绝对值达到浮点常数 1e40 的原始中心或半径。输出半径小于 $2\cdot10^{40}$。输入的精确二进选择量也在这个范围内，见下节。正分母门槛使除法中间结果远小于溢出量级。以下界只需对每个原语成立，无需假定整棵表达式的运算深度。

第 303–321 行。把两个输入球视为精确闭区间 $a\pm e,b\pm f$。以未舍入中心为基准，理想半径 $R$ 对加减为 $e+f$，对乘法为 $|a|f+|b|e+ef$，对除法为 $(e+|a/b|f)/(b-f)$。最后一式直接由 $(a+\delta)/(b+\gamma)-a/b=(\delta-(a/b)\gamma)/(b+\gamma)$ 得到。

* 加减半径只有一次加法。乘法半径的每一项最多经历一次乘法和两次加法，共五个可能引入加性误差的节点。故两者送入 pub 的半径均至少为 $(1-u)^3R-5\eta$。
* 除法的计算分母 $\widehat d=\operatorname{fl}(b-f)$ 满足代码的严格阈值，故实差 $d>5\cdot10^{-13}$，且 $\widehat d\le(1+2u)d$。分母消去不破坏这个相对界。令 $t=\operatorname{fl}(a/b)$。括号内对 $|t|$ 的补量在与 $|t|$ 相加前至少为 $9.9\cdot10^{-16}(1+|t|)$，这是两次普通舍入加常数转换后的保守下界。再经历一次加法仍超过 $|t|+2u|t|+2\eta$，故括号的浮点值至少为 $|a/b|$。其后乘 $f$、加 $e$、除 $\widehat d$ 各一次，给出原始半径下界 $(1-u)^3 R/(1+2u)-10^{14}\eta$。其中两处分子加性误差最多按 $1/\widehat d<2\cdot10^{12}$ 放大，末次商另损失至多 $\eta$。
* pub 中半径的乘法和最末加法再计两次。按最差的除法估算，$R$ 的系数至少是
$$
(1+9.7\cdot10^{-15})(1-u)^5/(1+2u)>1 .
$$
中心补量在这次加法后仍贡献至少 $9.8\cdot10^{-16}(1+|x|)$，足以覆盖 $2u|x|+2\eta$ 和上述累计小于 $10^{15}\eta$ 的加性损失。特别地，中心相消为零、个别乘积下溢为零都保留外包。取负为精确操作，绝对值与正部是 1-Lipschitz。整数幂逐次乘。
* up、dn 先对 $a\pm e$ 舍入，再加或减外补量，后者在末次舍入前至少为 $9.9\cdot10^{-16}(1+|a|+e)$。首次和末次舍入合计的绝对误差小于 $3u(1+|a|+e)+2\eta$。故向外有效。branchMax 取两个上界之大者，作为导数上界使用。err 只在活动量上界严格为负时略去该折点。

## 2. 真值与候选值的分界

* 逐表按 KT、LT、NT 和 S85 清单查了 36 个文件、35 个不同哈希。M880 有两个相同副本，S 末端复用 K880。每张表均有 114 个乘子，最大绝对分子 4,137,875,903,514。原始十进制整数与解析后的整数一致。单位、尺度和模型由入口检查。四个统计量分子按千分位转换，乘子按十亿分位转换。截点、门槛和固定有理常数通过 dc。下附试验用整数交叉乘积检查这些实数均落在各自转换球内，包括 Python 将正门槛写成八位小数后的值。只核对所列文件，不保证任意外部 JSON 均合法。
* K 取浮点候选的精确二进值，先查正，再用球算术检查 $sK^2>rW$。候选的平方根无需精确。每个盒的梯度参数在 16 个顶点间保持不变。第 396 行检查 $p\le t\le1$、正比例参数及符号，第 397 行在第二个缺损分支中排除跨零。第 444–447 行的 adj 检查 $\omega\ge0,\theta\in[0,1]$，实际配方分母必须通过 dv 严格验正。低侧切点可以是任意有限实数。高侧取任一符号均为上界，在 $\epsilon h<a$ 时它至少是 $1-h^2$。每种帽的参数及选项均在盒级确定，未按顶点切换。所有实际非零 mix 只反尾。
* 支撑线先选整数 $P,A,B$，要求 $P\ge0,A,B>0$，四阶版相当于 $P=0$。整数取法可任意，ceil9 使用 BigInt 分别上取整，$R$ 的系数 $1\pm h\ge0$。独立合并同类项复算全部 4,608 组斜率与截距，含重复表。常数线 1 来自梯度长度上界。只允许斜率索引 $-128,\dots,128$。
* 熵系数以 64 项有理和确定。试验改用奇数乘积和统一幂次作公分母，逐表比较向上取整结果。熵分支逐顶点核查 $x=1-\epsilon h$ 的上界 $y$ 满足 $0<y<.26$。严格小于浮点 .26 也严格小于有理 .26，因为两者之间不可能再有可表示的浮点数。真实 $x\ge0$ 由 $|h|\le1$ 保证，仿射性保证整盒满足范围。$x^2\log(2/x)$ 在此递增且凸，包括零处的连续延拓。倍增至 $Y\in[1/2,1)$ 完全精确，$z=1-Y$ 也精确。第 386–390 行的 Horner 式等于
$$
(n+1)\cdot .693147181+\sum_{j=1}^{19}\frac{z^j}{j}+\frac{z^{20}}{20Y}.
$$
这从上控制 $\log(2/y)$，尾项用 $j\ge20$ 的几何级数。$\log 2$ 可由 $2\sum_{k=0}^{15}3^{-2k-1}/(2k+1)+2\cdot3^{-33}/(33(1-1/9))<.693147181$ 上包。浮点对数只影响候选选择。

## 3. 覆盖与终止

哑位下真实切片满足 $t_0=t_1,t_2=t_3$。两个尾点的布尔标签是两种符号，互换尾点同时反转奇分量、$Z,P_o$，空间式不变，所以只需检查无序的 $++,+-,--$ 三类，正是 labs 的 0、1、4。哑位 $v,B,Q$ 恒为零，只消去两个自由导数量。有关行删除规则见 [Span.md](../span9/Span.md)。

第 512–544 行每次把选中的一个等边方盒同时二分两轴。其左下、右上两个闭子盒完整覆盖对角线，公共中点重复保留。深度至多 36，端点、半宽、中心都是精确二进数。缓存按几何盒复用，不包含随另一对或标签变化的权重。节点及深度上限触发异常。二叉计数等式是辅助检查，覆盖来自每次递归的几何构造。

第 278–296 行只有在浮点预判通过后才调用 certify，预判自身没有接受路径。debug 返回值只在抛出深度异常前打印。严格核对每个盒重查 $4\times4$ 个顶点。两半轴分别取 $Z=\pm t/(1-t)$，乘 $(1-t)^4$ 后，幂系数按 $1,4,6,4,1$ 除得到 Bernstein 控制值。线性误差在两个符号下均作扣减。先用 dn，再乘 $2^{24}$，该缩放精确。向下取整后绝对值必须小于 $2^{51}$，中点递归的两数之和小于 $2^{52}$，平均及向下取整均可精确计算。逐次向下只减小控制值。每个通过的终止段均要求全部五个值非负。深度 15 仍不能证明即失败，交由空间细分处理。所得是空间门槛的非严格下界，严格余量由各表后续有理扣减与转移另行判定。

## 4. 可复现的独立整数检查

在包根目录把下方 JavaScript 代码块原样送给 Node.js 24 的标准输入。脚本只读取原始文件，在内存中取出待测运算和支撑线参数。用 $2^{-1074}$ 作统一整数单位精确表示所有有限 binary64 数，检查每对输入球的四角真值。样例包含次正规边界、下溢、中心相消、分母接近阈值和大尺度。另用整数算式核查有理输入及支撑线。2026 年 12 月 15 日使用 Node.js 24.22.3 的结果为

~~~text
Ball [ 44100, 44100, 44100, 7350 ]
Files, unique, rows, max numerator, lines 36 35 114 4137875903514 4608
~~~

~~~javascript
'use strict'
const fs=require('node:fs'), crypto=require('node:crypto'), ok=require('node:assert/strict')
const read=p=>fs.readFileSync(p,'utf8'), hash=p=>crypto.createHash('sha256').update(fs.readFileSync(p)).digest('hex')
const four='span9/FourSpace.js',skew='flipplus/SkewSpace.js'
ok.equal(hash(four),'d20bb284a00d72c567aa4d3b50677045d63b705874beabaadd0b7e903037fe08')
ok.equal(hash(skew),'d370bd8f8792cdcb5197b114e759e0126782fc7e4eda0d58870c7aed2e7f6f8d')
ok.equal(hash(four),hash('low/m10/FourSpace.js'))
let source=read(four), other=read(skew)
ok.equal(source.slice(source.indexOf('function slope')),other.slice(other.indexOf('function slope')))
ok.equal(source.split('// Supporting lines')[0],other.split('// Supporting lines')[0])
const body=source.slice(source.indexOf('class Ball'),source.indexOf('function strictCore'))
const {ad,su,mu,dv,up,dn,dc}=Function('const {abs,max}=Math;'+body+';return {ad,su,mu,dv,up,dn,dc}')()
const S=1n<<1074n, buf=Buffer.alloc(8)
function I(x){
  ok(Number.isFinite(x))
  buf.writeDoubleLE(Math.abs(x))
  let n=buf.readBigUInt64LE(), exp=n>>52n, mant=n%2n**52n
  return (x<0?-1n:1n)*(exp?(mant+2n**52n)<<(exp-1n):mant)
}
const ends=o=>[I(o.x)-I(o.e),I(o.x)+I(o.e)]
function encl(o,n,d){
  let [l,r]=ends(o)
  ok(d>0n && l*d<=S*n && S*n<=r*d)
}
const xs=[0,Number.MIN_VALUE,2**-1022-Number.MIN_VALUE,2**-1022,2**-1000,2**-538,
  2**-537,2**-512,2**-80,1e-12,1.0000000000000002e-12,1e-8,.1,.5,
  1-2**-53,1,1+2**-52,8192,8192+2**-39,1e12,1e19]
const bs=xs.flatMap(x=>[x,-x].flatMap(t=>[0,Number.MIN_VALUE,1e-15,x*(1-2**-53),x].map(e=>({x:t,e}))))
let counts=[0,0,0,0]
for(const a of bs){
  let A=ends(a)
  ok(I(dn(a))<=A[0] && I(up(a))>=A[1])
  for(const b of bs) {
    let B=ends(b)
    for(const [k,fn] of [ad,su,mu,dv].entries()){
      if(k===3 && !(b.x>b.e && b.x-b.e>1e-12))continue
      let t=fn(a,b)
      for(const u of A)for(const v of B){
        if(k===0)encl(t,u+v,S)
        if(k===1)encl(t,u-v,S)
        if(k===2)encl(t,u*v,S*S)
        if(k===3)encl(t,u,v)
      }
      counts[k]++
    }
  }
}
console.log('Ball',counts)
const M=10n**6n, T=32768n, G=10n**9n
const ceil=(x,y)=>(x+y-1n)/y
let nFiles=0,nLines=0,maxcoef=0,uniqs=new Set(),keys
function decimal(s){
  const [a,b='']=s.split('.')
  ok(b.length<=9)
  const x=BigInt(a+b.padEnd(9,'0'))
  encl(dc(Number(s)),x,G)
  return x
}
for(const c of ['0.2','0.4','0.04','0.16','0.693147181'])decimal(c)
for(const [dir,file] of [['span9','KT.py'],['span9','LT.py'],['low/m10','NT.py'],['flipplus','S85.json']]){
  let s=read(dir+'/'+file), isS=dir==='flipplus'
  let rows=JSON.parse(isS?s:s.split('=')[1].replaceAll('(','[').replaceAll(')',']').replaceAll("'",'"'))
  for(let row of rows){
    const [name,lo,hi,digest]=isS?[row[0],row[1],row[1],row[2]]:
      file==='KT.py'?['K_'+row[0]+'_300_610_677',...row.slice(1)]:row.slice(1)
    const f=dir+'/'+name+'.json'
    ok.equal(hash(f),digest)
    nFiles++;uniqs.add(digest)
    let raw=read(f),t=JSON.parse(raw)
    const re=/^ *"([^"]+)": *(-?\d+|true),? *$/gm
    const pairs=[...raw.replaceAll('\r','').matchAll(re)]
    ok.equal(pairs.length,Object.keys(t).length-1+Object.keys(t.multipliers).length)
    ok.equal(new Set(pairs.map(v=>v[1])).size,pairs.length)
    for(const [,k,v] of pairs)if(v!=='true')ok.equal(BigInt(v),BigInt(t.multipliers[k]??t[k]))
    keys??=Object.keys(t.multipliers).sort()
    ok.deepEqual(Object.keys(t.multipliers).sort(),keys)
    for(const [k,v] of Object.entries(t.multipliers)){
      ok(Number.isSafeInteger(v))
      maxcoef=Math.max(maxcoef,Math.abs(v))
      encl(dc(v/1e9),BigInt(v),G)
      if(/^(D|LD|S4|T4|hg|N|W|mix|grad|cut)/.test(k))ok(v>=0)
      if(k.startsWith('grad'))decimal(k.split(',')[1])
      if(k.startsWith('cut'))decimal(k.slice(3))
      if(k.startsWith('mix') && v)ok(/^mix-?1,0$/.test(k))
    }
    for(const z of [t.a,t.m,t.w,t.wh])encl(dc(z/1000),BigInt(z),1000n)
    const targets=[lo,hi].map(v=>{
      let x=decimal(v)
      ok(x>0n && x%10n===0n)
      let s=String(x/G)+'.'+String((x%G)/10n).padStart(8,'0')
      ok.equal(decimal(s),x)
      return s
    })
    let code=isS?other:source
    code=code.slice(0,code.indexOf('function slope'))
      .replace('gs.push(R/1e9);','lines.push(['+(isS?'P':'0n')+',A,B,R,U]);gs.push(R/1e9);')
    let run=Function('require','__dirname','process','console','lines',code+';return {Ce,gs,gc}')
    let lines=[]
    let {Ce,gs,gc}=run(require,dir,{argv:[0,0,name,targets[0],String(t.bound4),String(t.w)]},{log(){}},lines)
    ok.equal(lines.length,128)
    let k=BigInt(t.a)**2n
    let odds=Array.from({length:64},(_,j)=>BigInt(2*j+1)),prod=odds.reduce((a,b)=>a*b)
    let sum=odds.reduce((s,d,j)=>s+prod/d*k**BigInt(j)*M**BigInt(63-j),0n)
    encl(dc(Ce),ceil(2n*G*prod*M**64n,(M-k)*sum),G)
    for(let j=1;j<=128;j++){
      let [p,q,d,r,u]=lines[j-1].map(BigInt), m=BigInt(j*j)
      let h=BigInt(t.bound3||0), Q=BigInt(t.bound4)
      ok(p>=0n && q>0n && d>0n)
      let varnum=(Q-M)*M+p*p+2n*p*h
      ok.equal(r,ceil(G*((q*q+M*M)*T+d*M*(T/2n-m)),(2n*q+p)*M*T))
      ok.equal(u,ceil(G*(varnum*T*T+(d*m)**2n),d*(2n*q+p)*T*T))
      encl(dc(gs[j]),r,G)
      encl(dc(gc[j]),r+u,G)
      nLines++
    }
  }
}
console.log('Files, unique, rows, max numerator, lines',nFiles,uniqs.size,keys.length,maxcoef,nLines)
ok.deepEqual(counts,[44100,44100,44100,7350])
ok.deepEqual([nFiles,uniqs.size,keys.length,maxcoef,nLines],[36,35,114,4137875903514,4608])
~~~
