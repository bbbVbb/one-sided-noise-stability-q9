# 九阶单坐标近场与小相关补段

## 1. 结论和尺度

在任意正有限维均匀符号立方体上，取平衡指示函数 $f$ 和符号函数 $g=2f-1$。设 $0\le a\le1$，$p=(1-a)/2,\ q=1-p,\ r=a^2$，各位独立以概率 $p$ 翻转的噪声算子为 $T_a$。记
$$
 m=\max_i|\widehat g_i|,\qquad \delta=(1-m)/2,\qquad U=T_af,\qquad
 M=p^9+q^9,\qquad \Delta_9=M/2-\mathbb E U^9,\qquad D_9=256\Delta_9.
$$

**定理**　若 $m\ge.70$，或同时满足 $m\ge.60,\ a\le.28$，则
$$
 \Delta_9\ge\frac{\delta r(1-r)}{102400}.
$$
具体地，在这些条件下，$a\le.19$ 时 $\Delta_9\ge\delta r/4000$，$a\ge.19$ 时 $D_9\ge\delta(1-a)/200$。在 $0<a<1$ 时，$\Delta_9=0$ 恰对应带符号坐标给出的指示函数。$a=0,1$ 时所有平衡指示函数均取等。若允许负相关，$T_{-a}f(x)=T_af(-x)$ 可归约至正相关。

这是第二轮八阶近端方法的九阶版本，另加入双变量指数矩。全部小数均为精确有理数。反射达到 $m$ 的坐标使相关非负，沿该位写 $f_-=k,\ f_+=1-l$。平衡性给 $\mathbb E k=\mathbb E l=\delta$。令 $K=T_a k,\ H=T_a l$ 为余坐标上的噪声值，则
$$ U_-=p(1-H)+qK,\qquad U_+=q(1-H)+pK . $$
无需压缩，也允许 $k=l=1$。$a=0,1$ 或 $\delta=0$ 可直接计算，以下除涉及闭区间验证时外设 $0<a<1,\delta>0$。记
$$ F=256(U_-^9+U_+^9-M),\qquad \mathbb EF=-512\Delta_9=-2D_9. $$
对于 $a\ge.19$，我们的目标是 $\mathbb E F\le-\delta(1-a)/100$，用 $r(1-r)\le 2(1-a)$ 即得定理。

## 2. 谱、超收缩和小集

令 $b_j$ 为 Walsh 第 $j$ 层，$w_j(b)=\|b_j\|_2^2$。由独立性 $T_\rho b_j=\rho^j b_j$，故 $T_\rho$ 自伴。以下使用
$$
 \|T_\rho b\|_s\le\|b\|_{1+(s-1)\rho^2}\quad(s>1),\qquad
 \|T_\rho b\|_s\ge\|b\|_{1+(s-1)\rho^2}\quad(0<s<1,\ b\ge0),
$$
其中 $0<\rho\le1$，$\|b\|_s=(\mathbb E|b|^s)^{1/s}$。

为明确反向式，给出共同证明。写 $\mathcal L=\sum_i(I-\mathbb E_i)$，$\mathbb E_i$ 表示仅平均第 $i$ 位，$\mathcal L$ 的第 $j$ 层乘子是 $j$。熵 $\operatorname{Ent}(v)=\mathbb E(v\log v)-\mathbb Ev\log(\mathbb Ev)$ 对非负 $v$ 凸，因为它是 $\mathbb Ee^w\le1$ 时 $\mathbb Evw$ 的上确界，后者由对密度 $v/\mathbb Ev$ 用 Jensen 并取 $w=\log(v/\mathbb Ev)$ 得到，零值取极限。按一位分解为该位条件熵均值与条件均值之熵，用凸性归纳，得 $\operatorname{Ent}(v)\le\sum_i\mathbb E\operatorname{Ent}_i(v)$。等权两点上 $\operatorname{Ent}(A^2,B^2)\le(A-B)^2/2$，因为齐次化为 $A^2=1+t,B^2=1-t,\ 0\le t\le1$ 后导数比较归结为 $\operatorname{artanh}t\le t/\sqrt{1-t^2}$，再求导即得。对 $A>B>0$，积分柯西给出
$$
 (A^{s/2}-B^{s/2})^2\le\frac{s^2}4(A-B)\frac{A^{s-1}-B^{s-1}}{s-1}.
$$
两式合并得 $\operatorname{Ent}(v^s)\le s^2\mathbb E[v^{s-1}\mathcal Lv]/(2(s-1))$。令 $v=T_{e^{-t}}b$，$b>0$，$s(t)=1+(s(0)-1)e^{2t}$，则
$$
 \frac{d}{dt}\log\|v\|_s=
 \frac{s'\operatorname{Ent}(v^s)/s^2-\mathbb E[v^{s-1}\mathcal Lv]}{\mathbb Ev^s}.
$$
因 $s'=2(s-1)$，上式在 $s>1$ 时非正，在 $0<s<1$ 时非负。从 $s(0)=1+(s-1)\rho^2$ 积分至 $-\log\rho$ 得两式。非负输入取极限，一般正向式另用 $|T_\rho b|\le T_\rho|b|$。

对均值为 $\delta$ 的指示函数 $b$，
$$
 w_1(b)\le A\delta,\qquad
 A=.412\ \ (\delta\le.16),\qquad A=.50\ \ (\text{任意 }\delta).
$$
后一式由奇层质量 $\mathbb E(b(X)-b(-X))^2/4\le\delta/2$ 得证。对前一式，设 $u=w_1(b)>0,\ L=b_1/\sqrt u=\sum c_iX_i,\ D=|b(X)-b(-X)|$。则 $d=\mathbb ED\le2\delta$ 且 $2\sqrt u=\mathbb E[(b(X)-b(-X))L]\le\mathbb ED|L|$。由 $\mathbb E L^4=3-2\sum c_i^4$ 得 $4u\le d(d+\sqrt{2d(1-d)})$。在 $\delta\le.11$ 时右侧在 $d\le.22$ 上递增，故 $u/\delta\le\delta+\sqrt{\delta(1-2\delta)}<.412$。

对 $.11\le\delta\le.16$，反设 $u>.412\delta$，则 $|c_i|\le\delta/\sqrt u<5/8$。相位 $z_i=2.8|c_i|$ 至多 $1.75$，总平方为 $7.84$。因 $\cos(1.57)>0$ 且 $\sin z\ge z-z^3/6\ge0$ 在此段成立，负因子必有 $z_i>1.57$，绝对值至多 $.18$，最多三个负因子。若乘积为正，零个负因子用 $\cos z\le e^{-z^2/2}$，由 $(\log\cos z)'=-\tan z\le-z$ 可证。两个负因子时，对余者同样估计。因此
$$\mathbb E\cos(2.8L)=\prod_i\cos z_i\le\max(e^{-3.92},.18^2e^{-(7.84-2\cdot1.75^2)/2})<.02.$$
`level` 验证 $x\ge0,\ e=0,1$ 上的支持式
$$ ex\le-.074+.2373x^2+.0876\cos(2.8x)+1.087e .$$
在 $x\ge5$ 以 $-1$ 代余弦后右减左在 5 为正且递增。在 $x=5t,\ 0\le t\le1$，以 34 次 Taylor 下界代替余弦，多项式减余弦的 34 阶导数为 $14^{34}(\cos(14t)-1)\le0$，此前各阶导数在零处为零。乘 $10000\cdot34!$ 后以第 6 节的 Bernstein 变换及二分验证。$\cos(1.57)$ 同理用十次下界，正指数用正项部分和下界。取 $x=|L|, e=D$ 得
$$2\sqrt u\le-.074+.2373+.0876\cdot.02+2.174\delta<2\sqrt{.412\delta}.$$
末式由凹性检验两个端点即可，矛盾。

## 3. 小相关 $0<a\le.19,\ 0<\delta\le.20$

在任一片写 $x=(1\pm am)/2,\ \omega=(1+rm)/2,\ v=r\delta\omega$，
$$ U_\pm=x+\sqrt v\,G,\quad G=T_a F_c/a,\quad F_c=Z_\pm/\sqrt{\delta\omega},
\quad Z_-=qk-pl-a\delta,\quad Z_+=pk-ql+a\delta .$$
$\mathbb E F_c=0$ 且 $\mathbb E Z_\pm^2=(p^2+q^2)\delta-2pq\mathbb Ekl-r\delta^2\le\delta\omega$。将 $G=O+B$ 分为奇频和偶频，$d$ 记 $F_c$ 的偶层能量。偶层不含常数，故 $\mathbb EG^2\le1-(1-r)d$，$\|B\|_2\le\sqrt{rd}$。第 $j$ 层及以上的输入经 $T_a/a=T_{1/\sqrt3}T_{\sqrt3 a}/a$ 的 $L^2$ 到 $L^4$ 范数至多 $3^{j/2}a^{j-1}$。用 $j=2,3$，对一次项另用线性和四次矩，三角与柯西不等式得
$$\|B\|_4^2\le9rd,\qquad \|O\|_4^2\le(\sqrt3+27r^2)(1-d)\le1.8(1-d).$$
含奇数个 $O$ 的项期望为零。故 $|\mathbb EG^3|\le(3\|O\|_4^2+\|B\|_4^2)\|B\|_2\le5.4\sqrt{rd}$，$\mathbb EG^4\le1.8^2(1-d)^2+6\cdot1.8(1-d)9rd+(9rd)^2\le3.24$，这里 $27r\le1.8$。

对 $-x\le z\le1-x$，$(x+z)^9$ 三阶 Taylor 余项除以 $z^4$ 后为 $504\int_0^1(1-t)^3(x+tz)^5dt$，随 $z$ 增大，故上界为右端所得
$$\psi(x)=56x^5+35x^4+20x^3+10x^2+4x+1.$$
在 $z=\sqrt v G$ 时取期望，除去 $x^9$ 后除以 $r\delta$。二次和三次项中与 $d$ 相关的部分至多 $-36x^7\omega(1-r)d+84x^6\omega\sqrt v\,5.4a\sqrt d$，配方得
$$\mathbb E U_\pm^9\le x^9+r\delta R(x),\qquad
R(x)=36x^7\omega+49x^5\omega v\,5.4^2r/(1-r)+3.24\psi(x)\omega v.$$
由 $1-m^2=4\delta(1-\delta)$，
$$
 \frac{M-x_-^9-x_+^9}{r\delta}=\frac{1-\delta}{64}
 [36+126r(1+m^2)+84r^2(1+m^2+m^4)+9r^3(1+m^2+m^4+m^6)].
$$
`center` 在 43 个有理矩形上，以最小 $r,m$ 和最大 $\delta$ 估计右式下界，以最大 $\omega,v,r$ 和分别最大的 $x_\pm$ 估算 $R(x_-)+R(x_+)$ 上界，前者至少超过后者 $1/2000$。这给出 $2\Delta_9\ge r\delta/2000$。

## 4. 基础距离带 $0<\delta\le.12,\ .19\le a\le1$

对均值 $\delta$ 的指示函数 $b$ 和 $V=T_ab$，取 $A=.412$，有
$$
\begin{aligned}
 \mathbb E(V^2-r bV)/\delta&\le(1-r)\delta+A r(1-a),\\
 \mathbb E(V^2-a bV)/\delta&\le(1-a)\delta,\\
 \mathbb EV^2/\delta&\le(1-r^2)\delta+r^2+A(r-r^2).
\end{aligned}
$$
第一式正层乘子 $a^{2j}-r a^j$ 中只有第一层可能为正，第二式所有正层均非正。第三式第二层及以上用 $r^2$，总正层质量为 $\delta(1-\delta)$。另由超收缩 $\mathbb EK^9/\delta\le X=\delta^{8(1-r)/(1+8r)}$。

`near9_table.json` 的参数节点依次含
$$\alpha,\ c_k,c_l,\ b_K,b_H,\ u_K,u_H,\ w,\ v_K,v_H,\ s_K,s_H .$$
$\alpha,u_i,v_i,s_i,w$ 均非负，其余自由。令 $P_0=\alpha+c_k k+c_l l+b_K K+b_H H$，$(V_i,e_i)$ 分别为 $(K,k),(H,l)$。证书同时证明
$$
\begin{aligned}
 F&\le P_0+wK^9+\sum_i[u_i(V_i^2-r e_iV_i)+v_i(V_i^2-a e_iV_i)+s_iV_i^2],\\
 \alpha/\delta+B_0+B_1\delta+wX+(1-a)/100&\le0,\\
 B_0&=c_k+c_l+b_K+b_H+\sum_i[Ar(1-a)u_i+(r^2+A(r-r^2))s_i],\\
 B_1&=\sum_i[(1-r)u_i+(1-a)v_i+(1-r^2)s_i].
\end{aligned}
$$
第一式在所有标签 $(k,l)\in\{0,1\}^2$ 和全部 $K,H\in[0,1]$ 成立。取期望除以 $\delta$ 再用第二式得所需界。

固定 $a$，第二式左侧关于 $\log\delta$ 凸，只需验证每个距离子带的两端。首带 $\alpha=0$，只需上端。距离分点为 $0,.02,.05,.08,.10,.11,.12$。固定正距离端点时，$L=\log(1/\delta)>1.8$，且
$$ \frac{X''(a)}{X(a)}=\frac{144L}{(1+8r)^4}[1+(144L-16)r-192r^2]>0 .$$
括号内为凹二次式，检验 $r=0,1$ 即可。故在参数段上用 $X$ 两端上界的弦，乘非负仿射系数 $w$ 后方向保持。

## 5. 两个新距离带

仍用第 4 节第一条谱界。另令 $B=k-3l/2,\ V=K-3H/2$，则
$$
 \mathbb E(kH-lK)=0,\qquad \mathbb E(V^2-aBV)\le(1-a)\delta^2/4 .
$$
前者由自伴性，后者因常数层 $\mathbb E B=-\delta/2$ 且其余乘子非正。两份表的节点前十列为
$$\alpha,c_k,c_l,b_K,b_H,\lambda,u_K,u_H,v,w .$$
第一份追加第十一列 $y$，第二份视 $y=0$。仅 $u_K,u_H,v,w,y$ 要求非负。验证的两式为
$$
\begin{aligned}
 F&\le P_0+\lambda(kH-lK)+\sum_i u_i(V_i^2-re_iV_i)+v(V^2-aBV)+w\Phi-yH^{1/3},\\
 \alpha+L_0\delta+L_1\delta^2+wZ-yR_c&\le0,\\
 L_0&=c_k+c_l+b_K+b_H+(1-a)/100+Ar(1-a)(u_K+u_H),\\
 L_1&=(1-r)(u_K+u_H)+(1-a)v/4 .
\end{aligned}
$$
以下选取确保 $\mathbb E\Phi\le Z,\ \mathbb EH^{1/3}\ge R_c$，因此第一式在完整标签和方形上成立、第二式在参数带上成立，即推出 $\mathbb EF\le-\delta(1-a)/100$。

* `near9plus_table.json` 对应 $.12\le\delta\le.15,\ .19\le a\le1$。取 $A=.412$，$\Phi=e^{10(K-1)}$，$Z=[\delta+(1-\delta)e^{-10r}]^{1/r}$。反向超收缩用目标指数 $1/3$、初始指数 $1-2r/3$，得 $R_c=\delta^{1/(3-2r)}$。
* `near9mix_table.json` 对应 $.15\le\delta\le.20,\ .19\le a\le.28$。取 $A=.50$，$\Phi=e^{8(K-1)-10H}$，
$$ Z=[\delta+(1-2\delta)e^{-8r}+\delta e^{-18r}]^{1/r},\qquad y=0 . $$

指数矩统一从 $\mathbb E e^{T_aC}\le(\mathbb E e^{r C})^{1/r}$ 得到。对 $1+C/j$ 用目标指数为 $j$ 的正向超收缩，$j>\|C\|_\infty$，两边取 $j$ 次幂，令 $j\to\infty$。有限立方体下逐点极限合法，因 $[1+(j-1)r]/j\to r>0$。第一份取 $C=10(k-1)$ 直接成立。第二份取 $C=8(k-1)-10l$，令 $\tau=\mathbb Ekl$，则
$$
 \mathbb E e^{r C}=\delta+(1-2\delta)e^{-8r}+\delta e^{-18r}
 -\tau(1-e^{-8r})(1-e^{-10r}).
$$
最后一项非正，因此双变量界不要求两片互斥。

$Z$ 关于距离为非负仿射函数的 $1/r$ 次幂，故凸。$R_c$ 关于距离凹，$L_1\ge0$，所以期望条件只需验证两个距离端点。各个 $Z$ 括号内均为非负权重和为 1 的指数和，其对数为凸函数且在 $r=0$ 取零，故对数除以 $r$ 不减，$Z$ 不减。$R_c$ 随 $r$ 不增。因此可在每个参数子段使用其右端的 $Z$ 上界和 $R_c$ 下界。

## 6. 整数检验怎样覆盖连续区域

### 共同网格和 Bernstein 控制

每个参数节点存储相关参数整数和系数整数向量，分别除以 $N=10^6,W=10^8$。相邻节点间按 $a$ 仿射插值。程序检查节点顺序、长度、整数类型、带的端点与乘子符号。每个距离带均覆盖相应的完整相关闭区间。

Bernstein 基 $\binom ni t^i(1-t)^{n-i}$ 非负且和为一，控制值非负足以证明多项式非负。$t^j$ 的控制值为 $\binom ij/\binom nj$。`halves` 按 de Casteljau 规则在中点二分，省略除二并将两个子段统一乘 $2^n$。所有分支均须通过。`level` 以次数 34 用这一规则，其余证书均用次数 9。参数方向 `prod` 将线性因子的端点卷积，不足九个时补 $(1-t)+t$，输出含因子 $\binom9i$。参数控制值的公共倍率为 $WN^9\binom9i$。

空间方向使用
$$ F=\sum_{j=0}^9 C_jK^j(1-H)^{9-j}-C_0,\qquad
 C_j=\tfrac12\binom9j[(1-a)^j(1+a)^{9-j}+(1+a)^j(1-a)^{9-j}] .$$
$C_0=256M$。$K^t(1-H)^{9-t}$ 在下标 $i,j$ 处的控制值为 $\binom it\binom{9-j}{9-t}/[\binom9t\binom9{9-t}]$，仅 $j\le t\le i$ 有贡献。$252$ 可被全部九次二项式系数整除。`point` 计算第 4 节点态式右减左的控制值，再乘 $252^2$。第 5 节 `spatial` 的多项式部分另乘 $4$，因此 $v$ 的二次系数为 $(4,-12,9)v$，线性系数为 $av(-4k+6l,6k-9l)$。每个参数控制值与标签组合都须通过。普通 `cover` 若未直接证非负，则沿一轴二分，再转置换轴。非多项式项先按下述规则向不利方向包围，再按控制值检验。

### 期望侧的取整

用 $E=10^{14}$ 存储定点界。对 $0<x\le1$，先将 $x$ 倍增至 $[1/2,1]$，每次累计 $\log 2$。对归约后的 $-\log x$ 使用 $z=(1-x)/(1+x)\in[0,1/3]$ 和 $2\sum_{j=0}^{17} z^{2j+1}/(2j+1)$ 下界，$\log2$ 取 $z=1/3$。每份余项至多 $2\cdot3^{-37}/(37(1-1/9))<10^{-17}$。`neglog` 检验下界超过 $1.8$ 并向下舍入。`xp` 对 $8L(1-r)/(1+8r)$ 向下舍入，再取正指数部分和至 89 次，各项逐步向下舍入，倒数向上舍入得到 $X$ 上界。用弦替代后，$d=100\delta$ 为距离端点整数，`near9.py` 的 `bound` 在参数倍率之外正是第 4 节期望式左侧再乘 $1000Ed$，其中 `C0` 已含 $1000(B_0+(1-a)/100)$。

`eneg` 同样以 79 次正指数部分和及倒数给出负指数上界。`price` 用它估计 $Z$ 括号内各指数，再对括号上界取负对数下界，除以 $r$ 向下舍入，再次调用 `eneg`。`rootcost` 则对归约中每个对数另加 $10^{-17}$ 作上界，除以 $3-2r$ 得 $0<t<3$，对 $e^{-t}$ 取 25 次 Taylor 下界并向下取整。该下界为正，因为误差至多 $3^{26}/26!<e^{-3}$。`price_check` 可独立二分参数段，其多项式、$w$、$y$ 三组数组在细分前分别乘 $252/\binom9i$ 统一尺度，故不改变原仿射插值。二分深度 $n$ 时将右端 $\mathrm{right}/(2^nN)$ 向上取到 $1/N$ 网格，仍为有效上界。`L0,L1` 各含 1000 倍，故 $10^7\alpha+100dL_0^{\rm code}+d^2L_1^{\rm code}$ 表示期望多项式部分乘 $10^7$。加上指数与反向幂项时再统一乘 $E$。每个子段均须证非正。

### 指数项与反向幂的空间控制

对 $x=(j+t)/l,\ 0\le t\le1$ 和 $0<\lambda\le10$，令 $b=\lambda(l-j)/l$。用
$$
 e^{\lambda(x-1)}\ge
 \frac{\sum_{i=0}^9(\lambda t/l)^i/i!}{\sum_{i=0}^{44}b^i/i!+b^{44}/44!}.
$$
分母是上界，因为第 44 项后相邻项比至多 $10/45$。`lower` 计算右侧的九次控制值，乘 $E$ 逐个向下取整。所有控制值非负。

* `near9plus.py` 在相应 $w$ 非零时沿 $K$ 做三次二分，取 $\lambda=10,\ l=8$。多项式部分乘 $E$，指数部分乘 $2^{27}$ 匹配二分尺度，均保留空间公共倍率。若 $w=0$ 直接把多项式乘 $E$。对 $H\in[j/2^n,(j+1)/2^n]$，取 $u=2j+1,\ h=u/2^{n+1}$。凹性给 $H^{1/3}\le h^{1/3}(2+H/h)/3$。`rootupper` 以整数二分并回代验证 $v^3\,2^{n+1}\ge E^3u$。在第 $i$ 列，切线的九次控制值乘 $E$ 不超过 $\lceil v(18u+2(9j+i))/(27u)\rceil$。扣除这些界乘非负 $y$ 后检验。`revcover` 沿任一轴二分时 $y$ 同乘 $2^9$，预分八片时同步乘 $2^{27}$。仅沿 $H$ 分裂时更新 $j,n$。允许每个子段重新取切线，因 $y$ 的每个参数控制值非负。
* `near9mix.py` 在 $K,H$ 两轴各作两次二分，取 $l=4$。指数项为 $e^{8(K-1)}e^{10((1-H)-1)}$，故 $K$ 段 $k$ 的第 $i$ 个下界控制值和 $H$ 段 $h$ 所对应的反向段 $3-h$ 的第 $9-j$ 个下界控制值相乘。这是独立变量的张量积，给出有效下界。多项式额外乘 $E^2$，指数部分匹配二分倍率 $2^{36}$。

## 7. 复跑

将三份程序与相同前缀的三份 `_table.json` 放在同一目录，Python 3.10 或更新版本运行下列命令，仅需标准库。

~~~text
python -B near9.py
python -B near9plus.py
python -B near9mix.py
~~~

| 验证器 | 距离带 | 参数段数 | 空间叶片 |
|---|---|---:|---:|
| `near9.py` | $[0,.12]$ | 153 | 40172 |
| `near9plus.py` | $[.12,.15]$ | 35 | 43265 |
| `near9mix.py` | $[.15,.20]$ 且 $.19\le a\le.28$ | 2 | 1492 |

另由第一份完成小相关全带和小集一次谱界。三份均用显式失败检查，表格生成时的数值求解不参与证明。合计 190 个参数段、84929 个空间叶片。上述定理不包含 $m<.60$ 的一般情形，也未单独处理 $.60\le m<.70,\ a>.28$。

