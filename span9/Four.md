# 用偏置方向的四阶矩控制九阶梯度

## 已核验的三个窗口

在本目录用 Python 标准库运行 `python -B four.py --space`。程序按 SHA256 锁定三张 `four_*.json`，用 Node 24 单线程验算六个空间端点，再用有理数计算整个 $W$ 区间及噪声参数迁移。省略 `--space` 时假设表中空间下界。日志 `four.log`。以下采用 `ODE.md` 的 $D=D_9=256\Delta_9$，$W$ 为一次谱质量，$m$ 为最大一次系数绝对值。每行均覆盖全部维数、$W\in[.57,.65]$。表格内的有限小数都是确切有理数。

|中心 $a_0$|$m$ 至多|两端空间 $\Phi$ 下界|空间叶数|中心 $D-\kappa D'>$|扩展的 $a_*$|扩展后 $D(a_*)>$|
|---|---|---|---|---|---|---|
|.85|.15|.15，.145|1808，6365|.133|[.8476,.8511]|.015|
|.90|.20|1，1|1440，1211|.944|[.8955,.904]|.095|
|.945|.30|2.1，2.1|440，506|2.075|[.9413,.9484]|.14|

中心列无驻点要求。扩展列要求 $D'(a_*)=0$，若 $a_*<a_0$ 额外要求 $D''(a_*)\ge0$。因此整个盒内不可能有非正局部极小值。三行各自是局部结论，不宣称三个相关区间已连通。

## 四阶矩引理

对平衡符号函数 $f$ 令 $h=T_af,\ s=1-a^2$。给定真实输入 $x$，其噪声样本 $Y$ 的坐标独立，$\mathbb E Y_i=ax_i$。记 $\xi_i=(Y_i-ax_i)/\sqrt{s}$，$D_i$ 为带符号半差分。固定 $x$ 后
$$
 \mathbb E f(Y)\xi_i=\frac{\sqrt s}a x_iD_i h(x),
 \quad \mathbb E \xi_i^2=1,\quad \mathbb E \xi_i^4=\frac4s-3.
$$
第一式可对其余坐标条件化，第三式由两点分布直接展开。令 $c_i=\widehat f(\{i\}),\ W=\sum c_i^2>0,\ m=\max_i|c_i|$，$K=a\sqrt{W/s}$。选择 $d_i=\pm c_i/\sqrt W$，使各 $d_i\mathbb E f(Y)\xi_i$ 非负。令 $T=\sum d_i\xi_i$，则
$$
 \frac1K\sum_i |c_iD_i h(x)|=\mathbb E f(Y)T\,,\qquad
 \mathbb E T=0,\quad \mathbb E T^2=1,\quad
 \mathbb E T^4=3+\left(\frac4s-6\right)\sum d_i^4
 \le 3+\left(\frac4s-6\right)_+\frac{m^2}{W}.
$$
这些条件对每个 $x$ 分别成立，故允许方向符号依赖于 $x$。

取任意 $K_4$ 不小于右端。令 $I$ 为 $f(Y)$ 出现较少一侧符号的指示量，平局时任取，$\beta=\mathbb E I=(1-|h|)/2$。两次使用 Cauchy 得
$$
 \mathbb E I T^2\le\beta+\sqrt{\beta(1-\beta)(K_4-1)},\qquad
 2|\mathbb E I T|\le F_4(\beta):=
 2\sqrt{\beta\left(\beta+\sqrt{\beta(1-\beta)(K_4-1)}\right)} .
$$
第一步对 $I-\beta,T^2-1$ 使用 Cauchy，第二步对 $I,IT$ 使用。由 $\mathbb E f(Y)T=2|\mathbb E I T|$，每一处 `N,W,grad,mix` 的梯度线性负项可用
$$
 \min\{b_i,F_4((1-|h_i|)/2)\}
$$
代替原 $b_i$。梯度平方项不动。该论证只需要四阶矩和尾坐标逐点独立，不需要高斯近似或单调性假设。

## 逐盒的仿射上界

对任意 $A,B>0$ 和 $u\in[0,1/2]$，由两次算术几何均值以及 $\beta(1-\beta)\le u^2+(1-2u)\beta$，有
$$
\begin{aligned}
 F_4(\beta)&\le A\beta+\frac{\beta+\sqrt{\beta(1-\beta)(K_4-1)}}{A}\\
 &\le A\beta+\frac{\beta+(K_4-1)/(2B)+B[u^2+(1-2u)\beta]/2}{A}\\
 &= U+2R\beta,\qquad
 U=\frac{K_4-1+B^2u^2}{2AB},\quad
 R=\frac{2(A^2+1)+B(1-2u)}{4A}.
\end{aligned}
$$
故 $F_4\le U+R-R\sigma h$ 对任一 $\sigma=\pm1$ 成立。取 $u=j^2/32768,\ 1\le j\le128$，$A,B$ 取正的百万分数。`FourSpace.js` 仅启发式使用浮点根号以选取 $A,B$ 的整数分子。随后用 BigInt 精确计算 $U,R$，分别向上取整到 $10^{-9}$。这是有效上界，因 $U+R(1-\sigma h)$ 中 $R$ 的系数非负。`gs` 存斜率大小，`gc` 存截距，`dc` 的转换球覆盖十进制真值。编号零另允许常值 1，因 $b_i\le1$。在每个空间盒中，对每个梯度点只选定一个非负仿射上界，随后完全按 `Span.md` 中协方差误差和 $\theta_i$ 分裂法验算，未用该文的高斯切线或 Stein 误差。

## 参数及独立复算

`verify4.py` 中数据字段 `bound4` 除以一百万即 $K_4$，用最大 $m$ 和最小 $W$ 检查上界。`FourSpace.js` 第三个命令行参数取这一整数，第四个参数取实际 $W$ 乘一千。例
~~~text
node --single-threaded --single-threaded-gc FourSpace.js four_900_200_570_650 1 4056326 650
~~~
其他步骤依 `Span.md` 的哑位与 $\sqrt W$ 插值，故引用 `../near9/StrictSpace.md` 的空间算法、`../flip/Interface.md` 的行论证以及 `../orbitplus/Path.md` 的无穷谱扣减。这里 $L$ 固定为 $3w_l-2m_{\max}^2$，对应的 `hg` 修补为零。两端空间下界只作为外层转移的起点。`verify4.py` 还按 `ODE.md` 的右侧微分不等式，增加四组适用高相关参数的有理候选，尾部截断起点由 64 加至 192。左侧仍用二阶条件的三阶导数界。其他探索脚本和拟合过程都不参与严格证明。

