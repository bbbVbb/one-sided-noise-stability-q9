# 九阶四点对偶接口，level 6

本接口用于固定 $2/5\le a<1$，写 $r=a^2,s=1-r$，其中高侧 Cap 只在该范围调用。每个 JSON 的 a,m,w 为实际值乘 1000，multipliers 逐个除以 scale 得乘子，未出现的项一律为零。切点直接在键名里用实际小数。空间目标 $[(1+a)^9+(1-a)^9]/4-\langle(1+h)^9\rangle/2+(9/2)A_e$，加上所有空间行（已扣每行自身常数及已知谱项）的乘子积。谱上界取剩余每一列与同一乘子内积的最大值，再乘 $1-W$。相减得驻点 $D_9=256\Delta_9$ 的下界。此处 $W=w$ 是确值。所有等式行系数任意，标为不等式的均按左侧 ≤ 右侧书写，要求非负乘子。

浮点参照接口为 orbit.py。初始化后不得同时使用不同 a 的实例，因为 flip.py 中参数保存在模块全局量。每个输入点 17 维，只有前八维参与消元。仅对合法乘子、各 mi5 大于 $10^{-10}$ 且消元后四次首项大于 $10^{-8}$ 的候选，optimum 的 check=True 使用未截断的四次全局极小根，不改变 j 或 Z 的允许范围。返回 val 已设 gamma=0，可直接对照未扣最终谱项的空间函数。

## 轨道和谱

反射并重排后，指定最大系数坐标 $X$，其余坐标为 $Y$。设
$$
g(X,Y)=u(Y)+Xv(Y),\quad m=\mathbb Ev,\quad L=mX+Z,\quad
Z=\sum_{i>1}c_iY_i,\quad W=\mathbb E L^2,\quad V=W-m^2 .
$$
$u,v$ 组成的向量取四个值 $(1,0),(-1,0),(0,1),(0,-1)$。$T=T_a$ 和 $\mathcal L$ 只作用在尾部坐标。写
$$
A=Tu,\quad B=Tv,\quad P=s(\mathcal L-I)A,\quad Q=s\mathcal L B,\quad
h=A+aXB,\qquad H=s\mathcal L h=sA+P+aXQ .
$$
尾部梯度大小为 $b=\sqrt{s/r}\|\nabla_Yh\|_2$，坐标差分取半差。原联合表中的总梯度平方在这里为 $b^2+sB^2$，原导数变量为 $P+aXQ$。

空间列包含 $(X,Y),(-X,Y),(X,-Y),(-X,-Y)$ 四点，分别各占四分之一。对尾部反点记 $f_e=(f(Y)+f(-Y))/2$、$f_o=(f(Y)-f(-Y))/2$。程序的 17 个字段依次为
$$
u(Y),v(Y),u(-Y),v(-Y),\ 
(A+B)(Y),(A-B)(Y),(A+B)(-Y),(A-B)(-Y),\
Z(Y),P_e,P_o,Q_e,Q_o,\ b_{++},b_{-+},b_{+-},b_{--}.
$$
最后四项符号以前者为 $X$，后者为 $Y$ 的取向。交换 $Y,-Y$ 亦会交换前两个二元组并令奇分量与 $Z$ 变号。故只需 10 个无序的取值对，每对有四个独立的切片后验变量，各在 $[-1,1]$ 上。

谱权是 $u,v$ 在尾度数 $k$ 上的质量 $U_k,V_k$。$U_0=0,U_1=V,V_0=m^2$，其余质量非负，总剩余质量 $1-W$。不要求同一尾度数上 $u,v$ 的交叉谱已知，此为松弛。

## 线性约束和字段

每行均取空间平均，除特别说明均为等式。代码的水平参数取 level=6。

* u,v,A,B,P,Q 分别扣除均值 $0,m,0,m,0,0$。
* Z2,Zu,ZA,ZP 分别表示 $Z^2-V,Zu-V,ZA-aV,ZP$。这里以及下文所有乘积中的 $Z$ 在 $-Y$ 处反号。
* Z2A,Z2B,Z2P,Z2Q 分别表示
$$
Z^2(A-ru),\quad Z^2(B-rv)-smV,\quad Z^2(P-sA),\quad Z^2[Q-2s(B-m)].
$$
* Z3A 表示 $Z^3(A-a^3u-asZ)$。T4 表示 $Z^4-3V^2\le0$。
* 行名 mi0 至 mi5 的 $i=0,1,2,3$ 依次用 $(u,A,P)_e,(u,A,P)_o,(v,B,Q)_e,(v,B,Q)_o$。对三元组 $(g_0,t,j)$，空间项为 $(g_0^2,g_0t,g_0j,t^2,tj,j^2)$。它们的谱项取相应奇偶的谱质量乘 $(1,a^k,J,a^{2k},a^kJ,J^2)$，其中 $J=s(k-1)a^k$ 对 $u$，$J=ska^k$ 对 $v$。第六项放宽为小于等于。计算时只把已固定的 $U_1,V_0$ 谱项扣入每个空间列。

上述等式均由尾部 Walsh 分解成立。$Z$ 本身就是 $u$ 的一次投影。$Z^2$ 只含零次和二次，$Z^3$ 只含一次和三次。$A-a^3u-asZ$ 的一次和三次项为零。T4 来自 $\mathbb E Z^4=3V^2-2\sum_{i>1} c_i^4$。

以下各式记 $K=a\sqrt{V/s}$。带下标 $x$ 的行固定 $X=x$，仅对 $Y$ 平均。

* Gx,Cx 为 $hH-rb^2$、$h^2H-2rhb^2$。S4 为 $h^3H-3rh^2b^2\le0$。它们来自逐边平均，S4 的平均恰为 $-2s\sum_{i>1}\mathbb E(D_i h)^4$。
* D 为 $u_e^2+v_o^2-2(1-m-V)\le0$。第一项和第二项合计平均后是全函数偶度质量。该行来自 JointSeven 第 (3) 式的证明，适用于全部 $m$。
* Nx 为 $Zh-Kb\le0$，Wx,η 为 $Z(h+\eta h^2/2)-Kb(1+\eta h)\le0$，$\eta=\pm1$。
* 对阈值 $c$，令 $\eta=1$ 若 $c\ge0$，否则取 $-1$，$R=(\eta(h-c))_+$。cut 行为 $\eta H R^2-2rb^2R\le0$，gradx 行为 $\eta ZR^2-2KbR\le0$。前者对四点平均，后者分切片。
* mixx,i 取 $f=h(X,-Y),h(-X,Y),h(-X,-Y)$ 三种，编号依次为 $0,1,2$。令 $J=s\mathcal L f$。约束为
$$
\mathbb E_Y Z\left[h+\tfrac12\left(hf+(fH-hJ)/s\right)\right]\le K\mathbb E_Y b(1+f).
$$

证明最后几类行时记 $M=\sum_{i>1} c_iY_iD_ih$。有 $|M|\le Kb$ 及 $\mathbb E_Y M=\mathbb E_Y Zh$。由逐坐标的乘法公式 $\mathcal L(Zh)-Z\mathcal Lh=Zh-2M$，乘以 $f$ 并用自伴性便得
$$
2\mathbb E_Y fM=\mathbb E_Y Z[h f+(fH-hJ)/s].
$$
用 $1+f\ge0$ 即得 mix 行。取 $f=\eta h$ 得 W 行，$f=0$ 得 N 行。cut 用沿边割线不大于端点导数的算术平均。grad 亦然，先将每个带系数的半差换为其绝对值上界，然后对同一顶点的尾坐标使用 Cauchy。不需假设任何方向上半差非负。

## 局部界

记 $C(t)$ 为以 $t$ 为均值的符号函数在有偏尾立方体上的一次质量上界，$d(t)=1-t^2-C(t)$。这里 $C$ 为旧 JointSeven 的低侧上界、熵上界、上一轮 Cap.md 高侧上界三者的最小值。令 $q=(1+a)/2,p=1-q$，固定 $(X,Y)$，$t_\pm=A\pm XB$，$k=|B|-B^2$。所加界为
$$
b^2+sB^2\le C(h),\quad b\le q\sqrt{C(t_+)}+p\sqrt{C(t_-)},
$$
$$
1-h^2-b^2-sB^2\ge
(1-t)d(t_+)+4p(1-p/t)k\qquad(p\le t\le1).
$$
第二条是一阶偏投影对两切片加权后的三角不等式。第三条的证明，设 $R_u,R_v$ 为 $u,v$ 的尾偏展开去掉常数和一次后的残差，$T_v$ 为 $v$ 的一次投影。对第一个坐标混合后，总残差为
$$
q\|R_u+XR_v\|^2+p\|R_u-XR_v\|^2+s\|T_v\|^2.
$$
从中扣去 $(1-t)\|R_u+XR_v\|^2$，前两项完成平方剩余至少 $4p(1-p/t)\|R_v\|^2$。该系数不超过 $s$，且 $\|R_v\|^2+\|T_v\|^2=\mathbb E_{\mathrm{bias}}v^2-B^2\ge k$。程序把 $t=2p\sqrt{k/d(t_+)}$ 截入 $[p,1]$，零分母时可直接取 $1$。另单独加入 $t=1$ 的界。


## 九阶追加行

令 $e_*=(g(X,Y)+g(-X,-Y))/2=u_e+Xv_o$，$L=mX+Z$，$V=W-m^2$，$J=s\mathcal L_{\rm all}h=H+asXB$。以下平均不带下标时取全部四点。

* St 为 $\langle(1+h)^8J\rangle-as((1+a)^8-(1-a)^8)/2$，总期望等于 $-2as D_9'(a)/9$，仅在驻点为等式。
* LD 为 $\langle e_*^2 L^2\rangle+.43(u_e^2+v_o^2)-.75+W-(m-.5)_+\exp(-4.9V)\le0$，对应第三轮第 30 行。
* S4t 为 S4 行减去 $sr^2(Z^4-3V^2)$，不等式。证明用固定 X 后各尾方向 $\mathbb E_Y Y_iD_i h=a(c_i+aX\widehat v_i)$，先对 Y 再对 X 做 Jensen，再用 $\mathbb E Z^4=3V^2-2\sum_{i>1}c_i^4$。
* hg0.2 与 hg0.4 为下式左右两侧，常数扣入空间，唯一剩余谱项为 $U_3$ 的系数 1。记 $t=.2,.4$，$L_0=3V-2\min(m,1-m)^2$。有
$$
(2t-3t^2L_0)Z^4-2tu_oZ^3-t^2(6V^3-9L_0V^2)\le U_3.
$$
照第三轮主稿第 38 行将 $g,L,w$ 换成 $u,Z,V$。这是因为 $u_1=Z$，三次投影范数只依赖尾单点系数，且余系数绝对值均不超过 $\min(m,1-m)$。此处不需要 u 本身为符号。
* cross0g,cross0j,cross0h 取全部偶分量，cross1 取全部奇分量，依次为 $uB-vA,\ uQ-v(P+sA),\ AQ-B(P+sA)$。全部均值为零，理由是尾噪声算子和尾次数算子互相交换且自伴。ZB、ZQ 两式为 $Z(B_o-av_o)$、$Z(Q_o-sB_o)$，均值为零，因为 Z 仅含一次项。
* 梯度 hinge 与普通 cut 均未除 $(1-|c|)^2$。对每个切片 $x$，mix 的编号 0,1,2 分别为仅尾反射、仅 X 翻转、同时反射。全体四点平均时分切片行权重是每个端点 $1/2$。

## 消元模板

对四个固定切片，目标关于每个 $b_i$ 只有 $C_i b_i^2+B_i b_i$，$B_i\le0$。若 $C_i\le0$ 取允许上端，否则将 $-B_i/(2C_i)$ 截到允许区间。剩余部分写成
$$
\sum_{j=0}^4d_jZ^j+\sum_{i=0}^3\{\alpha_i R_i^2+(\beta_i+\gamma_i Z+\eta_i Z^2)R_i\},
\qquad R=(P_e,P_o,Q_e,Q_o).
$$
各 $\alpha_i$ 就是 mi5 的乘子，$\eta=(p_{\rm Z2P},0,p_{\rm Z2Q},0)$。配方后减去四个平方分别除以 $4\alpha_i$，得到四次多项式。原始 $d_4$ 为
$$
p_{\rm T4}-as p_{\rm Z3A}-s r^2p_{\rm S4t}
 +\sum_{t=.2,.4}(2t-3t^2L_0)p_{\rm hg(t)} .
$$
其余项可直接从 LP.matrix 或 LP.optimum 的线性收集读取。所有参数表目前均为候选。

orbit.coeffs(lp,sign_id,posteriors) 返回消元后从常数到四次排列的系数矩阵、最优 b、b 上界和四点各根号内最小余量。输入 posteriors 各行为上述第 5 至第 8 个字段。若最后余量为负，应先检验可行性。此接口是浮点单点计算，不能直接作严格区间证书。

## 全谱与转移

给定 level 6 JSON，spectral.py 的 exact(key) 返回全谱有理上界、谱序号和尾度。默认逐列检查 $k<150$。每类每个奇偶组的 $a^k$ 与 $s(k-1+f)a^k$ 在 $k\ge150$ 单调下降，因为 $150a\le149$。故对 $k=150,151$ 分别保留常数项并去掉负系数的非恒定项，即得相应奇偶尾部的上界。transfer.py 和 Transfer.md 将固定 a 的中心空间下界迁移到正宽的 m,w 矩形，扣减和全谱上界都用 Fraction。中心空间下界需要单独认证。独立回代另见同轮 near9 的检查。
