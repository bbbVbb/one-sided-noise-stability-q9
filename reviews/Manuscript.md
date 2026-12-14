# 九阶主文的独立核对记录

2026 年 12 月 15 日，内部审阅。范围为 Proof9 下的 Paper.md、所引证明和验证器。以下检查未发现足以推翻主文推论的错误。结论以各附录中的局部证书确实成立为前提。

## 检查范围和判断

1. 对固定真值表，$a=|\rho|$，$D=256\Delta_9=[(1+a)^9+(1-a)^9]/4-\mathbb E(1+h)^9/2$。用 $a h'=\mathcal Nh$ 重新微分，得到 $Y-\mathbb EX=(2as/9)D'$，其中两处幂均为八次。若空间下界为 $T+\eta$，以同组乘子将导数行的期望改为 $Y$ 后谱上界为 $T$，则 $D-\lambda_{32}(2as/9)D'\ge\eta$。两片归一化则为 $D=-128(p^9+q^9)\mathbb E F_{\rm rel}$，驻点约束对未归一化的差微分。这与 NearJoint 的导数行相符。
2. 核对主文 §§2–5 所用局部结论和条件。$m\ge.70$ 以及 $m\ge.60$ 的低相关段可直接用 Near9。对 $\delta\in[.15,.20]$ 在 $[.28,.93]$ 取极小值。左端、右端、补片、其余内点分别有 $D/\delta\ge .0036,.03584,.0034,.005$。对 $m\le.60$ 在 $[.28,.99]$ 另取极小值，两端下界至少为 $.000784,.000995$。两次论证均无须把局部证书的端点另当作驻点。对高一次质量的多数分支使用的是 $\Delta_9>10^{-6}$，换算为 $D>.000256$ 即足够。中段 $D\ge.0001$ 结合 $\delta rs\le1/8$ 给出 $\Delta_9\ge\delta rs/320000$。外段与近坐标界也达到该常数。
3. 核对 §§4、6、7 的反足配对、立方恒等式、升降阶交换子、$P_2$ 及零阶项、局部二阶行。把第一绝对矩低频项中的 $S_6$ 换成 $M^2 S_4$，再写 $S_4=M^2 w-R$，扣除项的系数为 $c_0(1+M^2/(2w))/(4w^{3/2})\ge2\gamma$。与 $\mathbb E L^4=3w^2-2M^2w+2R$ 联合时，主文所用条件为 $0\le p_{35}\le\gamma p_{23}$。程序允许更一般的分拆，主文简化条件在全部 260 个端点均成立。令 $W$ 为表内整数 wh，真实上端 $W/10000$，两边平方、清分母后即 $256W^5 p_{35}^2\le797885^2p_{23}^2(2W+900)^2$。先检查符号再检验平方式。区间内由仿射插值保持。
4. 核对 §8 的条件偏置符号三、四阶矩及 Cauchy 约束。相邻中心间距 $d$ 满足 $\kappa_l>0,\ 0<d\le\kappa_r$ 时，权重 $A,B$ 非负且和为正。代入位移 $-td,(1-t)d$ 得二阶系数 $dB,-dA$。抵消只使用同一函数在两中心的证书。K、L、S、N 四段的参数范围和中心转移结论与 KLSN 及分段说明相符。最后至 $.945$ 的延伸依赖单侧微分不等式。
5. §9 的插值可由两重接触直接检查。$R''$ 在 $x=t^7$ 变量下为仿射函数减严格凹幂，两个正根给出正斜率和正截距，符号依次为正、负、正。由接触与 Rolle 定理，$R\ge0$。从 $A\ge0,\ A+pC\le0$ 得 $A+C\le0$，从而 $B+F\ge1$，保留两个端点中较小的下界。Parseval 的二阶下界、符号坐标等号、负相关反射、非指示函数的严格凸性扩展与主文相符。非指示函数扩展只声明普通比较和相应严格性。

## 独立计算

下列代码仅以 Node.js 标准库读取本包的 JSON，未导入原验证器。在包根目录将代码块交给 node 的标准输入即可复算，已用 Node.js 24.22.3 运行。输出的表行数与网格数分别如下。每个闭格都要求被一张完整表覆盖，分段边界一并计入。对不带显式质量上下端的切片表，质量适用范围依主文及附录指定，因此覆盖计算仍依赖那些解析适用条件。

|区域|表行数|独立划分的闭格数|
|---|---:|---:|
|低、高外段|8，32|24，80|
|低一次质量两段|14，53|26，126|
|中段 D、E 合计|95+35|225|
|近场驻点两块|共 74|114，61|
|40、50、55 三组切片|49，33，49|60，33，68|
|30 的一般质量段|133|528|
|30 的高质量两段|共 85|86，86|
|高相关两组直接界|13，7|13，7|

两组切片直接界还检查了第 66 项在所有表端点为零。二者无须驻点假设。中段网格为 75 个相关小段乘 3 个质量小段，全部覆盖 $m\in[0,.30]$。

对三位多数，按输入正位数 $0,1,2,3$ 归类。前两类后验概率为 $u_0=p^3+3p^2q,\ u_1=qp^2+2q^2p+p^3$，后两类为 $1-u_1,1-u_0$，权数为 $1,3,3,1$。用 $10^{120}$ 定点网格先连续开 144 次平方根，再用整数二进制乘幂恢复目标幂。底数在 $(0,1)$ 内，下界取指数 $2^{144}b$ 的上整，上界取下整。各次开方与乘法另向各自方向取整，平方根由相邻整数平方夹验。比较函数与目标函数相减须交叉取界。输出整数等于相应反向差界乘 $8\cdot10^{120}$。当 $p=.2506497395,\ b=9.861349946653405$ 时严格得到

$$
5.078412438224579004558\cdot10^{-19}
<-\Delta_b<
5.078412438224579004559\cdot10^{-19}.
$$

此值由三位多数给出，连续性足以推出主文的严格上界，不能据此定位真实临界点。

## 局限和整理建议

本次未逐叶重跑空间树，未逐项重建所有无限谱尾估计，未逐指令认证 NumPy 整数范围和 Node.js 浮点包围，也未检查排版、外部文献或最终压缩包。检查针对主文逻辑、附录的调用条件、选定公式及下列独立计算。建议在 §7 说明零系数可省去，在 §8 明列权重非负的间距条件，复算说明中单列三位多数程序。上述整理不改变数学判断。

## 复核代码

~~~javascript
const fs = require("node:fs"), assert = require("node:assert/strict");
const read = p => JSON.parse(fs.readFileSync(p, "utf8"));
const group = p => fs.readdirSync(p).filter(f=>f.endsWith(".json")).map(f=>read(p+"/"+f));
function grid(name, boxes, target, n) {
  assert.equal(boxes.length,n);
  const ranges = [0,2,4].map(i=>{
    const lo=target[i], hi=target[i+1];
    const cut = [lo,hi,...boxes.flatMap(b=>b.slice(i,i+2)).filter(x=>lo<x&&x<hi)];
    const sorted = [...new Set(cut)].sort((x,y)=>x-y);
    return sorted.slice(1).map((x,j)=>[sorted[j],x]);
  });
  let cells=0;
  for(const x of ranges[0]) for(const y of ranges[1]) for(const z of ranges[2]) {
    const cell=[x,y,z];
    assert(boxes.some(b=>cell.every(([l,h],i)=>b[2*i]<=l&&h<=b[2*i+1])),
           name+" uncovered "+JSON.stringify(cell));
    cells++;
  }
  console.log(name,n,cells);
}
const box = t => [t.lo,t.hi,t.ml,t.mh,t.wl,t.wh];
const sky = group("lead/skytables");
grid("low",group("outskirts/tables").map(box),[2800,4250,0,6000,0,7500],8);
grid("high",sky.filter(t=>t.lo>=9450).map(box),[9450,9900,0,6000,0,7500],32);
grid("diagonal",sky.filter(t=>t.lo>=4250&&t.hi<=7050&&t.wh<=5200).map(box),
     [4250,6850,0,6000,0,5200],14);
grid("adjacent",group("high/joint/tables4400").concat(group("high/joint/tables5200")).map(box),
     [6800,9450,0,6000,0,5200],53);
const mid=group("middle");
grid("middle",mid.map(box),[4250,8500,0,3000,5200,6770],130);
const counts = {D:0,E:0};
for(const file of fs.readdirSync("middle").filter(f=>f.endsWith(".json"))) {
  const t=read("middle/"+file), mode=file[0];
  assert(mode==="D"||mode==="E"); counts[mode]++;
  assert(t.ml===0&&t.mh===3000&&t.wl>0&&t.wl<=t.wh);
  for(const p of [t.left,t.right]) {
    assert([p[23],p[35],t.wh].every(Number.isSafeInteger));
    const u=BigInt(p[23]), v=BigInt(p[35]), W=BigInt(t.wh);
    assert(u>=0n && v>=0n);
    assert(256n*W**5n*v*v <= 797885n**2n*u*u*(2n*W+900n)**2n);
    if(mode==="E") assert(p[74]>=0);
  }
}
assert.deepEqual(counts,{D:95,E:35});
function slices(path,lo,hi,a,b,L,U,n,direct=false) {
  const boxes=read(path+".json").map(row=>{
    assert([7,10].includes(row.length));
    if(direct) assert(row.at(-1)[66]===0 && row.at(-2)[66]===0);
    return [...row.slice(0,4),...(row.length===10?row.slice(5,7):[0,750])];
  });
  grid(path,boxes,[lo,hi,a,b,L,U],n);
}
slices("nearjoint/table9",150,180,3200,9300,0,750,74);
slices("nearjoint/table9",180,200,2800,9300,0,750,74);
slices("nearjoint/table40",250,300,4200,8000,0,700,49);
slices("nearjoint/table50",225,250,4200,8000,0,690,33);
slices("nearjoint/table55",200,225,4200,8000,0,750,49);
slices("rev9/m30/table30",300,350,4200,9450,520,650,133);
slices("dual/Table30High",300,325,4200,9450,650,704,85);
slices("dual/Table30High",325,350,4200,9450,650,688,85);
slices("rev9/band40/Whole",250,300,8000,9450,0,750,13,true);
slices("rev9/Band",200,250,8000,9450,0,750,7,true);

// Independent evaluation of the majority witness.
const S=10n**120n;
const ceil=(n,d)=>(n+d-1n)/d;
function isqrt(n) {
  let r=1n<<BigInt(Math.ceil(n.toString(2).length/2));
  while(true) {
    const h=(r+n/r)>>1n;
    if(h>=r) {assert(r*r<=n&&n<(r+1n)**2n); return r;}
    r=h;
  }
}
function power(n,d,upper) {
  assert(0n<n&&n<d);
  const round=upper?ceil:(u,v)=>u/v;
  let x=round(n*S,d);
  const B=9861349946653405n*(1n<<144n);
  let k=upper?B/10n**15n:ceil(B,10n**15n);
  for(let i=0;i<144;i++) x=isqrt(x*S)+(upper?1n:0n);
  let y=S;
  while(k>0n) {
    if(k%2n) y=round(y*x,S);
    k>>=1n;
    if(k) x=round(x*x,S);
  }
  return y;
}
const d=10n**10n,p=2506497395n,q=d-p;
const u0=p**3n+3n*p*p*q, u1=q*p*p+2n*q*q*p+p**3n;
for(const up of [false,true]) {
  const post=[u0,u1,d**3n-u1,d**3n-u0];
  const val=post.map((x,i)=>[1n,3n,3n,1n][i]*power(x,d**3n,up)).reduce((a,b)=>a+b)
          -4n*(power(p,d,!up)+power(q,d,!up));
  const lo=5078412438224579004558n, unit=8n*10n**80n;
  assert(lo*unit<val && val<(lo+1n)*unit);
  console.log(up?"upper":"lower",val.toString());
}
~~~
