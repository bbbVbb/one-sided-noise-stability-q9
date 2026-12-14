# 四点模型的邻层谱与梯度改进

令 $a\in[.4,1)$，$s=1-a^2$，$r=a^2$。以下沿用同轮 flip/Interface.md 的平衡符号函数、尾变量 $u,v$、后验 $h=A+aXB$、导数 $P,Q$、最大一次系数 $m$、一次谱质量 $W$、尾一次投影 $Z$，以及 $V=W-m^2$ 和 $K=a\sqrt{V/s}$。四点模型的目标为 $D_9=256\Delta_9$，St 行的平均等于 $-2as D_9'/9$。本批表禁用 D、LD、S4、S4t 四行。

## 七条邻层等式

将 high/joint/Adjacent.md 的投影仅用于 $u$，允许 $u\in\{-1,0,1\}$。$u_0=0$，$u_1=Z$。若 $k,k+1$ 中偶者为 $d$、奇者为 $j$，记
$$
T_i=a^i,\quad J_i=s(i-1)a^i,\qquad
H_k=(T_d,T_j,J_d,J_j,T_dT_j,J_dT_j,T_dJ_j).
$$
七个 adj0 到 adj6 的空间行依次为
$$
Z(u_o A_e,u_e A_o,u_oP_e,u_eP_o,A_e A_o,A_oP_e,A_eP_o)-Z^2 u_e H_1 .
$$
其中 $H_1=(r,a,sr,0,a^3,sa^3,0)$。平均等于 $\sum_{k\ge2} H_k \mathbb E Z u_k u_{k+1}$，因为乘以 $Z$ 只将次数升降一阶，一、二次的交叉项是 $\mathbb E Z^2u_e$。对剩余谱令 $U_k=\mathbb E u_k^2$、$V_k=\mathbb E v_k^2$，有
$$
|\mathbb E Z u_k u_{k+1}|\le \sqrt{(k+1)V U_k U_{k+1}}.
$$
在 $k+1$ 元集合上写升阶系数为 $\sum_{i\in S}c_i\widehat u_k(S\setminus\{i\})$，按 $k+1$ 项作 Cauchy 后求和即可。对一组任意实乘子 $q$，将 $U$ 路径对角项取原矩阵中的 $k\ge2$ 次列内积，邻边权取 $(q\cdot H_k)\sqrt{(k+1)V}/2$，构造对称三对角矩阵。取向量分量模为 $\sqrt{U_k}$，每一项符号沿路径递推，使每条边的贡献非负，即得二次型上界。$V_k$ 路径 $k\ge1$ 仍对角。两路径共同谱上界乘 $1-W$ 即为扣减。统一替换 $V$ 为上界合法。全部次数的有理核见 orbitplus/path.py。

空间消元增量按 $q_0,\ldots,q_6$ 编号，在配方前增加
$$
Z(q_0u_o A_e+q_1u_e A_o+q_4 A_e A_o)-Z^2u_e(q\cdot H_1)
+Z[(q_2u_o+q_5 A_o)P_e+(q_3u_e+q_6A_e)P_o].
$$
四次首项不变。core.py 的训练在有限阶谱上用特征向量切割，不承担无限谱证明。

## Gaussian 梯度上界

本节仅用于 gradcap=true 的表，并引用 edge/Stein.md、edge/SteinPlus.md 第 (9) 式的逐偏置界。定义
$$
G(h)=\sqrt{2/\pi}\exp\!\left[-\frac12\Phi^{-1}\left(\frac{1-|h|}2\right)^2\right]
$$
并在两端令 $G=0$。设 $\delta$ 是 $d_i=|c_i|/\sqrt V$ 的一致上界。令 $\epsilon$ 是逐偏置的误差上界，即独立符号变量 $\xi_i$ 的均值为任意 $\pm a$ 且 $\sum d_i^2=1$ 时，对
$T=\sum_i d_i(\xi_i-\mathbb E\xi_i)/\sqrt s$ 和任意实数 $z$ 有
$$
\mathbb E|T-z|\le\mathbb E|N-z|+\epsilon,
$$
其中 $N$ 是标准正态。transferplus.stein 逐项按 SteinPlus 第 (9) 式算出一致上界，使用 $|A|/6=a\delta\theta/(6\sqrt{s})$ 项及关于 $\theta\in[0,1]$ 的二次式最大值。根号均用整数平方根的有理上界。对固定 $a$，误差界关于 $\delta$ 不减，因该式以 $W(\theta)\ge0$ 乘上幂次项，其他项系数非负。

固定 $(X,Y)$，独立地按均值 $aX,aY_i$ 产生噪声后的符号输入 $\xi_0,\xi_i$。记 $D_i h$ 为带顶点符号的尾坐标半差。则
$$
D_i h=\frac{aY_i}{s}\mathbb E[g(\xi)(\xi_i-aY_i)].
$$
把期望内第 $i$ 个中心变量乘以适当的固定符号，使其与 $g$ 的相关非负。由于上界对所有偏置方向一致，对该点选择符号仍合法。因此
$$
\frac1K \sum_{i>1}|c_i D_i h|=\mathbb E[g(\xi)T]
\le\mathbb E|N-z|+zh+\epsilon .
$$
对 $z$ 取下确界即 $G(h)+\epsilon$。原 Cauchy 界仍为 $b$，所以可将 N、W、mix、grad 四类行中梯度一次项的 $b$ 全部换成
$$
b_*=\min(b,G(h)+\epsilon).
$$
此处 $b^2$ 的出现均维持原状。特别地，对于 grad 行的 $R=(\eta(h-t))_+$，逐边有 $|D_i R^2|\le |D_i h|(R+R^{(i)})$。乘 $|c_i|$ 取平均后即由 $2K\mathbb E R b_*$ 控制，不需单调。N、W、mix 行仍用原来的非负权重乘 $|M|$，因为 $|M|\le\sum|c_i D_i h|$。

固定后验后单个梯度的空间代价为 $C b^2+B b_*$，其中 $B\le0$。若 $C\le0$ 取 $b$ 上端；若 $C>0$ 则取上端、$G(h)+\epsilon$、$-B/(2C)$ 中最小者。stein.py 使用此规则，只用于采样。严格的局部上下包络和空间递归由 span9 的单独验证器完成。

## 参数转移

常规四点表由 transferplus.interval 读取。实参数矩形为 $m'\in[m_l,m_h],w'\in[w_l,w_h]$，选
$$
V_{\max}=w_h-m_l^2,\qquad
\delta=\min(m_h,1-m_l,1/2)/\sqrt{w_l-m_h^2}.
$$
最大尾系数不超过 $\min(m',1-m')$，后者由任意两个一次系数绝对值之和不超过 1 得到。空间验证所用 $\epsilon$ 必须至少为 $\delta$ 对应的逐偏置误差。七个新增空间行都不显含 $m',w'$，使用相同的 $b_*$ 和上界 $b_*\le1$ 后，flip/Transfer.md 中带符号的梯度扣减保持成立。使用 $V_{\max}$ 的全谱上界，最后乘 $1-w_l$。windows.py 分块做这些运算，另含原版二阶导数驻点扣减。odeplus.py 可选用 span9/ODE.md 结论，对同时满足 $D'=0,D''\ge0$ 的点扩大噪声区间。

## 哑位特例

若额外引入一个函数完全不依赖的独立输入位作为 $X$，则 $v=B=Q=0$，两个 $X$ 切片相同，$u=g$，$V=W$。四点空间只有三种反足标签和两个后验实变量。dummy=true 表的 data.m 表示真实最大小系数的上界参数，而非哑位系数。除 hg 的 $L_0=3w-2m^2$ 与预定 $\epsilon$ 外，所有位置将哑位系数置零。$V_k$ 谱全零，因此删除 m2* 与 m3* 后只验 $U$ 路径。这里须明确调用谱核时传入 $V=W$。

band.py 的共用表将 data.w 设为 $w_l$，在同一拟合中用两端的 $\sqrt{W}$ 选择空间列，目标共用 $L_0$ 与误差帽，谱路径按上端 $W$ 拟合。精确转移只需 span9/span.py，不能对这些哑位表直接调用普通四点的 transferplus.interval。

## 三、四阶矩的梯度上界

哑位模型中 $V=W$。设真实最大一次系数不超过 $M$ 且 $W\ge w_l>0$。仍取上述独立偏置和 $T$，逐点调整方向后，再按需将全体符号反向。记 $I$ 是 $g(\xi)$ 取后验概率较小那个值的示性函数，$\beta=\mathbb EI=(1-|h|)/2$。可令
$$
x=\mathbb E IT\ge0,\qquad 2x=|\mathbb E g(\xi)T|=K^{-1}\sum_i|c_i D_i h|.
$$
单个标准化偏置符号的三阶矩绝对值为 $2a/\sqrt{s}$，四阶矩为 $4/s-3$。由独立性与 $\sum d_i^2=1$，
$$
|\mathbb ET^3|\le(2a/\sqrt{s})\sum d_i^3 \le 2aM/\sqrt{sw_l} \le H,
\quad
\mathbb ET^4=3+(4/s-6)\sum d_i^4\le 3+(4/s-6)_+ M^2/w_l\le Q.
$$
取非负 $p$ 和正数 $q,D$，写 $\sigma=Q-1+p^2+2pH$。由 $\mathbb E I(T-q)^2\ge0$ 和 $\operatorname{Var}(T^2+pT)\le\sigma$，
$$
(2q+p)x\le\beta q^2+\mathbb E I(T^2+pT)
\le\beta(1+q^2)+\sqrt{\sigma\beta(1-\beta)}.
$$
对任意 $\beta_0\in[0,1/2]$，
$$
2\sqrt{\sigma\beta(1-\beta)}
\le \sigma/D+D\{(1-2\beta_0)\beta+\beta_0^2\}.
$$
故 $2x\le R(1-|h|)+U$，其中
$$
R=\frac{2(1+q^2)+D(1-2\beta_0)}{2(2q+p)},\qquad
U=\frac{\sigma/D+D\beta_0^2}{2q+p}.
$$
SkewSpace.js 对 $\beta_0=j^2/32768$，$1\le j\le128$，取一组有理 $p,q,D$。浮点数只用于选取这三个参数。核检查各参数符号，以大整数对 $R,U$ 分别向上取整到十亿分位。$1-|h|\ge0$，故舍入有效。选择任一方位的直线 $R(1\pm h)+U$ 都给出全段上界。可与原 $b$ 和常数 1 取小，仅替换前述四类行的梯度一次项。$H,Q$ 以百万分位向上给出，verifyskew.py 用分数和平方逐表检查。此法不需要高斯误差估计，也不施加单调性。

对固定乘子设 $F(a)=D_9(a)-\kappa D_9'(a)$。空间核与谱核给出其两个 $W$ 端点的下界，再用 span9 的平方根插值规则覆盖中间 $W$。在不同噪声参数间另按 span9/Kcheck.py 的双中心方法插值。具体地，若 $D_9'(t)=0$，$t=a+u d$，$d=z-a>0$，两中心的导数因子记为 $k,q$ 且 $0<d\le q$，则 $F(a)$ 与 $F(z)$ 展开后，二阶导数的系数分别为 $d u(k+du/2)$ 与 $-d(1-u)(q-d(1-u)/2)$。将两个式子分别乘 $(1-u)(q-d(1-u)/2)$ 和 $u(k+du/2)$ 相加，二阶导数消去。以 $M_3$ 记全段三阶导数绝对值上界，Taylor 积分核在 $d\le q$ 下符号固定，剩余项绝对值分别至多 $M_3 d^2u^2(k/2+du/6)$ 和 $M_3 d^2(1-u)^2(q/2-d(1-u)/6)$。权重和两种误差各自单调，故分段端点的有理数估计足够。此处无需二阶导数非负。
