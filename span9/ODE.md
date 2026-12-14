# 单张九阶表的相关参数扩张

记 $g$ 为任意维平衡符号函数，$h=T_ag$，$W,m$ 分别为一次谱质量和最大一次系数绝对值。令
$$
 B(a)=((1+a)^9+(1-a)^9)/4,\qquad D(a)=B(a)-\mathbb E(1+h)^9/2=256\Delta_9.
$$
在以下闭盒内，对同时满足 $D'(a_*)=0,\ D''(a_*)\ge0$ 的点有表中严格下界，因而排除非正局部极小值。若仅取 $a_*\ge a_0$，还可删去二阶条件。这里 $a_0$ 在 A、B 为 $.68$，在 C 为 $.75$。有限小数均为确切分数。

|盒|$a_*$|$m$|$W$|$D(a_*)>$|
|---|---|---|---|---|
|A0|[.6755,.6825]|35/128|11025/16384|.003|
|A1|[.679,.68012]|[.265,.285]|[.66,.685]|.0005|
|A2|[.6775,.68075]|[.266,.282]|[.664,.682]|.001|
|A3|[.6768,.68125]|[.268,.28]|[.667,.68]|.001|
|B0|[.666,.695]|3/8|297/512|.04|
|B1|[.6783,.6805]|[.35,.425]|[.30,.61]|.002|
|B2|[.674,.685]|[.35,.425]|[.40,.60]|.02|
|C1|[.740,.762]|[.485,.52]|[.66,.70]|.005|
|C2|[.7395,.763]|[.48,.52]|[.66,.69]|.001|

在本目录用 Python 标准库运行 `python -B check.py`。它读入 `../flip/verify_windows.py` 中的哈希和中心空间下界，验算各中心 $m,W$ 转移及谱扣减，再用 `ode.py` 计算两侧附加扣减。独立的四维空间证明见 `../near9/StrictSpace.md` 和 `../near9/StrictSpace.js`。每行分别用 $m,W$ 两轴三等分作原表扣减，全区间作一次噪声扣减。以 A2、B2、C1 为例，$m,W$ 区间不变，$a$ 宽度相对 `../flip/Transfer.md` 的全驻点结果分别增至原来的 $65/3,22/3,22/3$ 倍。

## 共用入口

中心表联合已知谱及误差控制提供
$$ D(a_0)-\kappa D'(a_0)\ge b,\qquad \kappa=2a_0(1-a_0^2)p_{\rm St}/9\ge0.$$
若每侧上式左边至多 $\gamma D(a_*)+E,\ 0<\gamma\le1$，且 $b-E>0$，就得到 $D(a_*)\ge b-E$。`loss(a0,al,ah,wl,wh,kappa,minimum=True)` 接受有理数或十进制字符串，返回左右两侧 $E$ 的最大值。置 `minimum=False` 时两侧均对任意驻点有效。

## 左侧用极小点的二阶条件

记 $s=1-a^2,f=h'$。在区间 $[l,u]$ 上取
$$
 x=\max_{k\ge2} k u^{k-1},\
 y=\max_{k\ge2} k(k-1)u^{k-2},\
 z=\max_{k\ge3} k(k-1)(k-2)u^{k-3},\
 Q=\max_{k\ge2}k^3u^{2k-2}.
$$
各序列相邻比递减。令 $U,G$ 分别为 $W+(1-W)x^2,W+(1-W)Q$ 在 $W$ 端点处的最大值。Walsh 正交性给 $\mathbb E f^2\le U$，$\mathbb E\|\nabla f\|^2\le G$。$D_i$ 为带符号半差分。逐边使用
$$
 |D_i(f|f|)|\le(|f(X)|+|f(X^{(i)})|)|D_i f|
$$
及绝对半差分两端相同、$af=\sum_i D_i h$、偏 Parseval 的 $\|\nabla h\|\le a/\sqrt{s}$，有
$$
 a\mathbb E|f|^3=\sum_i\mathbb E D_i h\,D_i(f|f|)
 \le 2\mathbb E |f|\|\nabla h\|\|\nabla f\|
 \le 2a\sqrt{UG/(1-u^2)}.
$$
对 $D$ 求三阶导，令 $A=1+h$，随机项依次为 $-252\mathbb E A^6 f^3,-108\mathbb E A^7 f h'',-(9/2)\mathbb E A^8 h'''$。最后一项可将 $A^8$ 换为 $A^8-128$。于是
$$
 |D'''|\le M=126[(1+u)^6-(1-u)^6]
 +32256\sqrt{UG/(1-u^2)}+13824 y\sqrt{U(1-W_l)}
 +576 z\sqrt{1-W_l}.
$$
若 $a_*\le a_0$ 且 $D''(a_*)\ge0$，则 $D''(a_*+t)\ge-Mt$。令 $d=a_0-a_*$，$v=(d-\kappa)_+$。记 $B_2,C_2$ 为 `../flip/arc.py` 提供的 $-C_2\le D''\le B_2$ 常界，积分泰勒式给
$$
\begin{aligned}
 D(a_0)-\kappa D'(a_0)-D(a_*)&=\int_0^d(d-\kappa-t)D''(a_*+t)\,dt\\
 &\le B_2v^2/2+\min\left\{C_2\frac{\kappa^2-(\kappa-d)_+^2}2,\;
 M\left(\frac{d^3}3-\frac{(d-\kappa)d^2}2+\frac{v^3}6\right)\right\}.
\end{aligned}
$$
两项均对 $d\ge0$ 非降，后者在 $d\le\kappa$ 时为 $Md^2(\kappa/2-d/6)$，再往右为 $M\kappa^2(d/2-\kappa/6)$。故可代入 $d=a_0-a_l$。若无二阶条件只使用常界。

## 右侧用谱残差及二阶微分不等式

这一侧无需极小点条件。取 $L,H,c\ge0,\ t>0$，令 $\xi=h''-Lh'+Hh$。在 $a\in[l,u]$ 上构造 $\mathbb E\xi^2\le Z$。第 $k\ge1$ 层的乘子为
$$
 a^{k-2}[k(k-1)-Lka+Ha^2].
$$
`norm_bound` 用端点给方括号作区间界，外部幂取两端最大。对 $k\ge n\ge64$ 且 $u(n+1)^2\le n^2$，绝对值至多 $u^{n-2}(n^2+Lnu+Hu^2)$，因为各非负项递减。将一次层及余下各层平方上界分别按 $W$ 与 $1-W$ 加权，取 $W$ 端点最大值得 $Z$。

对 $A=1+h$ 用平方完成和 $\mathbb E\xi=0$。由 $0\le A\le2$ 有
$$
\begin{aligned}
 -36 A^7 f^2 &\le -72c A^8 f+36c^2 A^9,\\
 A^8h &\le A^9/2,\\
 \mathbb E(A^8-32)^2&\le96\mathbb E A^9+1024,\\
 -\mathbb E A^8\xi&\le\big[tZ+(96\mathbb E A^9+1024)/t\big]/2.
\end{aligned}
$$
由 $D''=B''-36\mathbb E A^7f^2-(9/2)\mathbb E A^8h''$，$\mathbb E A^8f=2(B'-D')/9$，$\mathbb E A^9=2(B-D)$ 得
$$
 D''-pD'+qD\le R,\qquad
 p=16c+L,\quad q=72c^2+(9/2)H+432/t,\quad
 R=\max(0,B''(u)-pB'(l)+qB(u)+(9/4)(tZ+1024/t)).
$$
在 $[a_0,a_h]$ 上令 $d=a_*-a_0\ge0$，$F(x)=D(a_*-x)$，则 $F''+pF'+qF\le R$，$F'(0)=0$。取 $G''+pG'+qG=0$，$G(0)=0,G'(0)=1$。若 $pd+qd^2/2<1$，则 $0<G'\le1$，$0\le G(x)\le x$。否则到 $G'$ 第一个零点之前 $G''\le0$，且 $G'(x)\ge1-px-qx^2/2>0$，矛盾。由卷积解公式，置 $I=\int_0^d(G+\kappa G')$，有
$$
 D(a_0)-\kappa D'(a_0)=F(d)+\kappa F'(d)
 \le(1-qI)D(a_*)+RI.
$$
这里初值 $F(0)$ 对应的齐次解为 $F(0)(1-q\int_0^x G)$，余项卷积核为 $G+\kappa G'\ge0$。又 $I\le d^2/2+\kappa d$。检验 $q(d^2/2+\kappa d)<1$ 即可按共用入口取 $E=R(d^2/2+\kappa d)$。程序对 $d=a_h-a_0$ 检验条件，更短距离一并覆盖。几组有理 $L,H,c,t$ 分别试验，和直接的 $D''$ 上界并列取最小。无需数值积分。

