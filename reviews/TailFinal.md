# 九阶中段 D、E 的有限截断与全谱尾复核

2026-12-15，内部反向审查。对象为 [Paper 第 6、7 节](../Paper.md)、[PowerC](../spectrum/PowerC.md) 第 6 节、[PowerD](../spectrum/PowerD.md)、[PowerE](../spectrum/PowerE.md) 和 [verify.py](../verify.py) 的 middle 入口。下文行号以 [powerE.py](../spectrum/powerE.py) 为准。[powerD.py](../spectrum/powerD.py) 自 `def boxprod(` 至文件末尾与 E 一致。

**结论。** 从平衡符号函数出发，两个截断交界均有足额的上界。独立展开得到最终指数余项至多为 20 个单位，较 [PowerC](../spectrum/PowerC.md) 使用的 29 更小，程序检查 40。已独立用大整数核过 130 表的 260 组端点与逐表截断。没有发现本部分阻碍作为待审计算机辅助证明提交的问题。

这里的结论依赖基础布尔行、第一绝对矩积分界、E 的偶层界及同表空间检验。本文检查它们进入谱式的方式，未另做整套空间复跑、其余参数分区或端到端形式化。

## 从实函数到第一道截断

用 $D$ 表示表内 `dim`，以 $D_9$ 表示 $256\Delta_9$。令 $g$ 为任意有限维平衡符号函数，缺失的层全部补零。取 $G_d=g_d$，$\mu_d=\|G_d\|^2$，$L=G_1$，$w=\mu_1\in[l,W]$。平衡及布尔性给出 $\mu_0=0$、$\sum_{d\ge1}\mu_d=1$。乘以 $L$ 的升、降阶部分互为伴随，分别生成 $P_d,R_d$。按每个输出集合用 Cauchy，再对输出求和，得到
$$
 \|P_d\|^2\le dW\mu_{d-1},\qquad
 \|R_d\|^2\le(d+1)W\mu_{d+1}.
$$
第二式用的是升阶映射的伴随范数。设 $M_d=P_d+R_d=(Lg)_d$。$g^2=1$ 还给出 $M_0=w$ 及 $\sum_{d>0}\|M_d\|^2=w-w^2$。两处尾质量收费分别使用 $\sum_{d>D}\mu_d\le 1-l$、$\sum_{d>D}\|M_d\|^2\le w-w^2$。

- 46–52 行在空间端扣掉 $eL^2$ 乘 $(a^2,a,sa^2,0,a^3,sa^3,0)$。因 $\mathbb E eL^2=\langle G_2,P_2\rangle$，首条边系数确为零。令 $Z_d=\langle G_d,R_d\rangle=\langle G_{d+1},P_{d+1}\rangle$。第 168–172、190–191 行对 $2\le d<D$ 的边各端放一半，在第 $D$ 层把整条边放入 $\langle G_D,R_D\rangle$。尾段的第一个 $Z_d$ 是 $Z_{D+1}$。
- 记 $n=74+\#\mathrm{cuts}$，E 表再加 1，$i_d=n+2+5(d-1)$。$p_{n+1}=\chi$ 加在每个奇层的 $G_d M_d$ 上，因 $\mathbb E oLe=0$，全部相加为零。这个等式不能只对有限段使用。$p_{i_d}$ 在 $d<D$ 的同边两端异号抵消。$2\le d<D$ 的交换子用 $\|P_{d+1}\|^2-\|R_{d-1}\|^2$，其系数逐 Walsh 集合为 $w-2\sum_{i\in A}c_i^2$。故上、下两侧加的都是非负量。第 188、204–208 行的号向与此相符。
- 第二、三槽以正质量减归一化范数平方。特殊的末层项为
$$
 p_{i_D+1}\left(\mu_{D+1}-\frac{\|R_D\|^2}{(D+1)W}\right)\ge0.
$$
第 216 行减去后半项，第 286、290 行只对 $d=D+1$ 加前半项上界。260 个端点中有 223 个这一槽严格为正。$D$ 层的第三槽仍对应 $R_{D-1}$。不会遗漏 $P_{D+1}$，它已经在尾部 $M_{D+1}$ 内。末层未使用的自由及交换子槽在原式中系数为零。
- $J_0=(Lj)_0=0$。零阶只收 $c(a)w^2$，其中 $c=p_{54}+ap_{56}+a^2p_{58}+p_{59}+p_{60}$。以中点切线替代后，第 178、236 行按 $\max(0,\sup c)(W-l)^2/4$ 付费，$\sup c$ 使用 Bernstein 上界。$P_1=0$，其余矩阵按 $P_d=dW P'$、$R_d=(d+1)W R'$ 做合同变换。交叉项的半整数在 `int` 转换前已经被偶整数 $3\cdot10^{30}/10^4$ 清分母。第 219–226 行检查全部主子式，故奇异矩阵也有效。控制次数 $\max(10,2D+4)+1$ 包括 $sa^{2D+2}$ 及仿射乘子。以同一非负平移 $\lambda$ 求和时，三类质量依次至多 $1,1,1-l$，给出 $(3-l)\lambda$。

## 从层内乘积到尾部上界

写 $E=[d\text{ 偶}]$、$T=a^d$、$J'=s(d-1)T$。第 141–178 行的五类常数按一阶、一般偶阶、三阶、一般奇阶、二阶排列。尾段 $d>D\ge3$ 的 $A$ 只需一般偶、奇两类控制上界。第 297–300 行补全的非常数对角恰为
$$
 p_{5-E}T^2+p_{7-E}T+p_{10-E}TJ'+p_{12-E}J'
 -p_{13}(T^2+sd a^{2d-2})+p_{21-E}(J')^2 .
$$
第 20、21 行原变量的平方含 $s^2(d-1)^2a^{2d}$。第 13 行保留了 $a^{2d-2}$，与 $s\sum_i(D_i h)^2/r$ 一致。

在 $D<d\le K$ 省略层下标。令 $H=(Lh)_d$、$J=(Lj)_d$。把 $P=M-R$ 直接代入两项谱乘子，得
$$
 H=a^{d-1}(M-sR),\qquad J=sa^{d-1}[(d-2)M+fR],\quad f=2-ds.
$$
记 $u=p_{55+E}a^{d-1}$、$v=p_{57+E}a^{2d-2}$、$x=p_{62+E}a^{d-1}$、$z=p_{64+E}a^{2d-2}$。由 $M^2,MH,H^2,MJ,HJ$ 直接合并得到
$$
 C=p_{53+E}+u+v+s(d-2)(x+z),\quad
 Q=s[-u-2v+fx+(f-(d-2)s)z],\quad F=s^2(v-fz).
$$
这分别是 $M^2,MR,R^2$ 的完整系数，乘积均指内积。第 303–311 行使用同式。第 312–316 行按偶、奇两个源阶恢复七项乘积系数 $\alpha$，每条边只出现一次。

于是剩余式为 $AG^2+BGM+CM^2+\alpha GR+QMR+FR^2$，其中 $B=(1-E)\chi$。**要先把 $C$ 换成上端 $\bar C$**，再令 $v_*=\eta-\bar C>0$。此时
$$
 -v_*\|M\|^2+\langle M,BG+QR\rangle
 \le \|BG+QR\|^2/(4v_*).
$$
即使 $BQ$ 变号，右侧仍用同一个固定分母。保留 $\eta\|M\|^2$ 后，$G^2$ 增 $B^2/(4v_*)$，$GR$ 的全系数变为 $\alpha+BQ/(2v_*)$，$R^2$ 变为 $F+Q^2/(4v_*)$。第 325–335 行先对 $BQ$ 作四角有向包围，加 $\alpha$ 后取绝对值。第 $d$ 层 $R^2$ 系数的正部乘 $(d+1)W$ 移入第 $d+1$ 层对角。$GR$ 经 Cauchy 后乘 $\sqrt{(d+1)W}$，作为对称矩阵的非对角还须除二，所以平方应乘 $(d+1)W/4$。

`UNIT` 为 $10^{16}$。对角与主元按 $10^{16}$ 缩放，非对角平方按 $10^{32}$ 缩放。向上取整用 $-\lfloor-x\rfloor$，有符号区间下端用整除向下取整。第 250–266 行从 $\rho$ 减去尾段首个完成配方的对角上界起，每次从新对角差中减去“平方上界除以前主元下界”的上舍值，得到主元下界。前主元必须严格正，末主元可为零。搜索仅返回实际检验合格的上端。$\eta$、$\rho$ 均非负，收费式因而可用前述质量上界。

**第二道截断。** 第 291–293 行对 $d>K$ 的基准式保留 $A^\infty_E,B,p_{53+E}$，只移出指数项。$K+1$ 承接 $K$ 的边和非负 $R_K^2$ 转移费。$K+1$ 至 $K+2$ 的新边为零，转移为零。$K+2$ 的对角覆盖另一奇偶。更高层只重复这两类纯对角，和 $K+1$ 同奇偶的纯对角不大于带转移费的该对角。由已证半正定性，每个已检验对角都不超过 $\rho$，故续接任意多层合法。参数上端、奇偶极限、$\chi$ 都不依赖未知维数。

## 隔离最终指数余项

记 $h_*$ 为相关上端，$p_*$ 为原表两端全部乘子绝对值的最大值。令 $U_*=p_*(K+2)^2h_*^K$。第 277 行的两个整数检查等价于
$$
 (K+2)^2 h_*\le (K+1)^2,\qquad 40U_*\le10^{-10}.
$$
第一条件给出 $(d+1)^j h_*^{k(d-1)}$ 对 $d>K$ 不增，只需 $0\le j\le2k$。逐项按下列方式独立估计。

1. 对角中六项绝对值之和逐层至多
$$
 p_*h_*^{d-1}\left[1+1+(d-1)+(d-1)+(1+d)+(d-1)^2\right]
 =p_*h_*^{d-1}(d^2+d+2)
 \le p_*h_*^{d-1}(d+1)^2 .
$$
乘以 $\mu_d$ 求和只需 **1** 个单位。这里 $d>K\ge4$，$a^{2d-2}\le h_*^{d-1}$。
2. $|\alpha_d|\le7p_* d h_*^d$，$|Z_d|\le(d+1)\sqrt{\mu_d\mu_{d+1}}$，且 $\sum_d\sqrt{\mu_d\mu_{d+1}}\le1$。边的合计费用至多 **7** 个单位。
3. 对 $H_d$ 和 $J_d$ 用 $\|u+v\|^2\le2(\|u\|^2+\|v\|^2)$。前者逐层上界为 $2(d+1) h_*^{2d-2}(\mu_{d-1}+\mu_{d+1})$，后者再乘 $(d+1)^2$ 即足够。因此
$$
 \sum_{d>K}\|H_d\|^2\le4(K+2)h_*^{2K},\qquad
 \sum_{d>K}\|J_d\|^2\le4(K+2)^3 h_*^{2K}.
$$
由 $\sum\|M_d\|^2=w\le1$ 和 Cauchy，$MH,H^2,MJ,HJ$ 各需至多 **2、4、2、4** 个单位。这里按每层最大乘子取界后统一求和，奇偶无需再加倍。

总计 $20U_*$。所有 $d>K$ 的非常数项已在以上三类中。第 23、35 行的虚拟拆分、66–73 行的固定费用和 E 的第 74 行都已进入奇偶极限，它们不产生额外的指数项。第 339 行统一加 $10^{-10}$，第 347 行将三类总费用向上取至 $10^{-12}$。

## 与主文的条件对应

- 主文第 7 节使用 $0\le p_{35}\le\gamma p_{23}$。将两边按非负数平方，得到 $256W^5p_{35}^2\le c_0^2p_{23}^2(2W+M^2)^2$。下方独立脚本逐端核过，故整段仿射插值成立，`split35` 的负项及剩余未覆盖项均为零。D 以常数、E 以端点弦控制 $w^{-1/2}$。需先用 $\sum\mu_d I_d=w$ 汇总后在 $w$ 处解释弦线，不能在外推点 $I_d=0,1$ 独立解释成倒平方根。对角末步上舍与 $p_{23}\ge0$ 相容。
- 行 66–73 的额外指示项只在 $d=2$ 出现。$L^4$ 有零、二、四阶，$y-a^4e$ 与之相乘只留 $rsG_2$。第 153–155 行的 $rs([d=2]/(2|q|)+|q|B_*^2)$ 对应 $2|uv|\le u^2+v^2$，空间端仅用 $q$ 的正负。E 的第 74 行对 $G^2$ 加 $p_{74}(.677-I_d-.2E)$，总和非负依赖 [Bands](../prior/audit6/small/Bands.md) 的第二行。`verify.py` 在谱计算后才删除两个向量的槽 74，首切点恢复至 74，无辅助槽错位。
- 同表空间下界为谱费用加 $.0001$。由 $Y_{32}-\mathbb E X_{32}=2asD_9'/9$，得到 $D_9-p_{32}(2as/9)D_9'\ge.0001$，在驻点才直接给 $D_9\ge.0001$。主文在固定 $g$ 的整个 $[.28,.99]$ 上取最小值，以其他分区覆盖余下驻点，端点依靠直接界。这里不要求任何单张表的端点也是驻点，不对乘子求导。仅有本段谱程序的返回值无法独立给出全局结论。

## 可复算的截断与符号检查

从 Proof9 根目录将下列 JavaScript 交给 Node.js 标准输入。只读取输入和源码，无第三方依赖。此项独立计算表内 $D$ 及按程序步长选出的 $K$，未重新调用 Python 谱程序。最后的摘要按默认字典序将 130 份 JSON 原始字节直接串接后取 SHA-256。检查对象为 `powerD.py` 的 SHA-256 前缀 `AC19202F92523762` 和 `powerE.py` 的前缀 `5C197B3CE4CF9A12`。

结果为 130 表、260 端，$14\le D\le67$，$55\le K\le268$。最大原始整数绝对值为 277252335699。$40U_* /10^{-10}$ 最大值在 `D_5200_6100_5800_6100.json`，向上取至十二位为 $.975782226312$。因而上述独立估计的指数尾不超过 $4.87891113156\cdot10^{-11}$。串接摘要为 `1c356b0bdd3e548a3b79bbfb29508863c4cb51279ade07660933c7642093d3f8`。

~~~js
const fs=require('fs'),assert=require('assert'), crypto=require('crypto');
const paths=fs.readdirSync('middle').filter(x=>x.endsWith('.json')).sort(), hash=crypto.createHash('sha256');
let K0=10000n,K1=0n,N=0,M=0,peak=[0n,1n,''], maxscale=0n,lead=0;
const B=10000n, counts={};
const [Dcode,Ecode]=['D','E'].map(x=>fs.readFileSync('spectrum/power'+x+'.py','utf8'));
const suffix=x=>x.slice(x.indexOf('def boxprod('));
assert(suffix(Ecode).startsWith('def boxprod(') && suffix(Ecode)===suffix(Dcode));
for(const file of paths) {
 const raw=fs.readFileSync('middle/'+file), t=JSON.parse(raw); hash.update(raw);
 const [l,W,m,h,D]=[t.wl,t.wh,t.mh,t.hi,t.dim].map(BigInt);
 assert(l>0n && l<=W && W<=B && m===3000n && D>=3n);
 assert((file[0]==='D'||file[0]==='E') && h<B && t.lo>0 && t.lo<=t.hi);
 const n=(file[0]==='D'?74:75)+t.cuts.length; 
 let A=0n;
 for (let p of [t.left,t.right]) {
  assert(p.length===n+2+5*t.dim && p.every(Number.isSafeInteger));
  p=p.map(BigInt);
  for (const z of p) A=z>A?z:(-z>A?-z:A);
  assert(p[23]>0n && p[35]>0n && 256n*W**5n*p[35]**2n*10n**12n <= 797885n**2n*p[23]**2n*(2n*W*B+m*m)**2n*B);
  assert(p[n]===0n && p.slice(n+2).every((x,i)=>i%5===0 || x>=0n));
  assert(p.slice(66,n).every(z=>z>=0n));
  if(file[0]==='E') assert(p[74]>0n);
  if(p[n+2+5*(t.dim-1)+1]>0n) lead++;
  M++;
 }
 let k=D+1n;
 for(;;k+=10n) {
  assert(k<20000n);
  const den=B**k,num=400n*A*(k+2n)**2n*h**k;
  if (h*(k+2n)**2n>B*(k+1n)**2n || num>den) continue;
  if (num*peak[1]>peak[0]*den) peak=[num,den,file];
  break;
 }
 K0=k<K0?k:K0; K1=k>K1?k:K1;
 counts[D]=(counts[D]||0)+1; maxscale=maxscale>A?maxscale:A; N++;
}
console.log(N,M,K0,K1,Object.keys(counts),peak[2],(peak[0]*10n**12n+peak[1]-1n)/peak[1],maxscale,lead,hash.digest('hex'));
~~~
