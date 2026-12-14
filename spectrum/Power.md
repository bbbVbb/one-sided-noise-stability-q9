# 固定九次以内多项式的谱界

[power.py](power.py) 与 [power_alt.py](power_alt.py) 的输入是原整数表另加一个 poly 字段。该字段是十个整数，常数在前，令 \(P(x)=10^{-10}\sum_{i=0}^9\mathrm{poly}[i]x^i\)。系数在整张表的相关窗口内固定。原表格式、谱行编号、端点、乘子和切点尺度均不变。普通九阶目标在 [primary.py](primary.py) 中按原归一化单独处理。

写 \(s=1-a^2,\ h=T_a f,\ j=s(N-1)h\)。若空间目标采用
\[
 D_P(a)=\frac{P(a)+P(-a)}4-\frac12\mathbb E P(h),
\]
空间第 32 行的期望为 \(\mathbb E[P'(h)(sh+j)/8]\)，则
\[
 Y_{32}=\frac{as}{16}\bigl(P'(a)-P'(-a)\bigr)
       =\frac{s}{8\cdot10^{10}}\sum_{i\in\{2,4,6,8\}}i\,\mathrm{poly}[i]a^i,\qquad
 Y_{32}-\mathbb E X_{32}=\frac{as}4D_P'(a).
\]
导数恒等式只适用于 \(P\) 固定的段。若 \(P\) 随相关分段变化，使用右端向左端的推论时还需核验交界处的值或跳变方向。若 \(\lambda_{32}>0\) 则导数项系数是 \(as\lambda_{32}/4\)，不是普通九阶归一化下的 \(2as\lambda_{32}/9\)。

主程序用 Horner 法分别构造 \(P'(a),P'(-a)\)，相减后直接替换第 32 行。调用 power.upper(t) 得到 Fraction 谱界 \(S\)。独立程序 power_alt.accepts(t,S) 将右端偶次幂按实际相关 \(a\) 展开后乘仿射系数，求全区间、全非负整数阶数的联合上界，成功需返回 True。次数至多 \(8+2+1=11\)。除第 32 行外沿用 [Spectrum.md](Spectrum.md) 的全部算术论证。两个程序在运行时互不调用，也不调用普通九阶验证器。

在本目录执行 `python -B power_check.py`，以固定随机种子给七张原始样表换上含正负系数的多项式，逐张计算并独立证明同一 \(S\)。另在十二个互异有理插值点比较减去零多项式的四类常数与原始第 32 行，两边次数均至多 11。额外用 \(P=8(1+x)^9\) 检验所有清分母系数与普通程序将第 32 行乘子乘 9 后相等。结果见 power_check.log (`power_check.log`)。命令行指定一个或多个正式表路径时，脚本直接读取各表自带的 poly 字段。这里不核验空间界或实指数目标到 \(P\) 的替换误差。

## 真实指数的误差和驻点转移

[approx.py](approx.py) 直接包围 \(F_\beta(h)=256((1+h)/2)^\beta\) 与给定 \(P\) 之差及导数，不要求知道 \(P\) 的拟合过程。指数为有理数 \(8\le\beta\le9\)。函数值和导数都对原 \(h\in[-1,1]\) 计。相应 \(D_F=128\Delta_\beta\)。

令 \(x=(1+h)/2,\ \theta=\beta-8\)。对 \(0<\theta\le1\) 写
\[
 x^\theta=1-\sum_{j\ge1}c_j(1-x)^j,\qquad
 r_0=1,\quad c_j=\theta r_{j-1}/j,\quad r_j=r_{j-1}-c_j .
\]
由二项式级数及 \(x\to0^+\) 的单调收敛，\(c_j\ge0,\ \sum c_j=1\)。若 \(T_N\) 取前 \(N\) 项，则全区间有
\[
 T_N-r_N(1-x)^{N+1}\le x^\theta\le T_N .
\]
若 \(\theta=0\)，直接以常数 1 计算。对 \(F_\beta\) 的第 \(r\) 阶导数，上下两端同乘 \(256\,2^{-r}\beta^{\underline r}x^{8-r}\)。取 \(p=8-r,\ n=p+N+1\)。在 Bernstein 次数 \(n\) 下，\(x^p(1-x)^j\) 的控制值为 \(\binom{n-p-j}{i-p}/\binom ni\)，越界组合数按零算。减去 \(P^{(r)}(2x-1)\) 的相应控制值，再对每个上下界分别细分。全过程有理，pair 输出按 \(10^{-14}\) 向外取整。默认 \(N=96\)，至多三层二分。

令 \(e=F_\beta-P\)。基准与函数期望的总权重各为 \(1/2\)，所以
\[
 |D_F-D_P|\le\frac12\operatorname{osc}(e).
\]
记 \(M=sN_{\rm deg}h\)，由平衡性 \(\mathbb E M=0\)。对每个阶数 \(d\ge1\)，算术几何平均给出
\[
 s d a^d\le s\sum_{j=0}^{d-1}a^{2j+1}=a(1-a^{2d})\le a,
\]
故 \(\mathbb E|M|\le\sqrt{\mathbb E M^2}\le a\)。把 \(e'\) 减去其区间中点，常数项与 \(M\) 的乘积均值为零。于是
\[
 \left|\frac{as}4(D_F'-D_P')\right|
 \le\frac{a(2-a^2)}{16}\operatorname{osc}(e').
\]
allowance 给出的误差为上面两项的上界，其中后一项乘 \(\max|\lambda_{32}|\)。若相关段跨越 \(\sqrt{2/3}\)，则 \(a(2-a^2)\le4\sqrt6/9<1.0887\)。这给出真实的 \(D_F-as\lambda_{32}D_F'/4\) 余量，即便相邻表的 \(P\) 不同也成立。若只用 \(D_P\) 自身的驻点，则先在同一 \(P\) 范围内闭合，再用函数值误差转移更紧。

[verify_poly.py](verify_poly.py) 对 lead/PolySpace.py 采用与 [verify_gram.py](verify_gram.py) 相同的替代控制值和 Gram 证明，同时调用 power 与 power_alt 两种谱方法。默认阈值 \(S+1/5000\)，可传 `--margin 1/10000`。若同时传 `--beta 8.1` 则按精确有理数 \(81/10\) 扣除真实目标及导数误差，并检验余量严格为正。脚本只检查所给表，不自动证明多个输入盒子的覆盖。`--smoke` 使用 .335 锚点之一和普通九次幂检验入口。

## 固定 8.1 多项式的统一传递

verify_transfer.py (`verify_transfer.py`) 只读输入，检查所有 810 表是否使用相同整数多项式，默认检查 lead/polydata 和 lead/broadtable。无需生成拟合多项式。对当前公共多项式，实际有理包围给
\[
 -340000000/10^{14}\le e\le351891044/10^{14},
 \qquad \delta=\operatorname{osc}(e)/2\le.00000345945522.
\]
该脚本只核验函数值转移，不声称每张表已通过谱或空间审查。所有表使用同一 \(P\) 时，可以先在整个验证段取 \(D_P\) 极小。若所有内驻点均有 \(D_P\ge\eta\)，且端点的真实差额 \(128\Delta_{8.1}\ge b\)，则整段
\[
 128\Delta_{8.1}\ge\min(\eta-\delta,\ b-2\delta).
\]
这一操作不要求第 32 行乘子同号。若端点已直接验证的是 \(D_P\ge b\)，则端点分支只需扣一次 \(\delta\)。注意不能从仅非负的真实端点推出固定统一正余量，仍须检查端点余量或使用独立的补充论证。
