# HighK 独立审核

## 结论与边界

本次审核通过。对任意有限维的平衡符号函数，令 $h=T_ag$，$W$ 为一次谱质量，$m$ 为最大一次系数的绝对值，并令
$$
D=\frac{(1+a)^9+(1-a)^9}4-\frac12\mathbb E(1+h)^9=256\Delta_9.
$$
在 $m\le .30,\ .61\le W\le .677,\ .88\le a\le .945$ 的闭盒上，**$D'=0$ 蕴含 $D>.01$**。这里没有用到 $D''\ge0$、单调压缩或 Stein 误差。没有给出盒中非驻点的逐点下界，也不能以此单项认定九阶全局成立。

审查时 SHA256 前十六位为 `HighK.md` 71A8D39CCA9680C4，`Kcheck.py` F6E6CF55F09F1FE5，`KT.py` 1D474E51BBF2069A，`FourSpace.js` D20BB284A00D72C5，`verify4.py` E865EAA5968002BA，`ode.py` CC6C7FEAD705C653，`../orbitplus/path.py` 2CEC4036699AD33F。八份 JSON 用 `KT.py` 中的完整哈希。单核运行 `python -B Kcheck.py --space`，八张表的 16 棵树共 15793 叶，逐项与 `K.log` 相符，七桥最小加权余量约 .0038112287854，末段约 2.91431407。空间部分按原程序逐式审核、复跑，没有另写第二套空间遍历器。文末另附不导入上述计算程序的有理数复算，只读取 `KT.py` 与原始表，采用独立的谱截断、单一 $W$ 上端谱界、七段齐次多项式与末段曲率估计。它也证出同一命题。

## 一、真实哑位与共同乘子

把一个完全无关的独立符号 $X$ 加在原函数前。写 $g=u(Y)+Xv(Y)$，此时 $u=g$、$v=0$，$Z=g_1$ 覆盖全部原始坐标，$\mathbb E Z^2=W$。记 $A=T_a u,\ B=T_a v=0,\ P=s(N-1)A,\ Q=sNB=0$，其中 $s=1-a^2,\ N=\sum_i D_i$ 为原坐标的次数算子，$D_i$ 为带符号半差。于是 $h=A$，$H=sNh=sA+P=as h'$。忽略 $v,B,Q$ 及所有含它们的交叉项、余谱只保留 $u$ 路径合法。特别是 `m25,m35` 用作正占位后，`point` 只配方前两个导数变量，且 `Z2Q` 已清零，故不改变四次首项。三组无序标签 `labs[0,1,4]` 恰列出 $(g(Y),g(-Y))=(+,+),(+,-),(-,-)$，交换尾反点同时变 $Z,P_o$ 的号。两对切片各在对角线上，二分保留子盒 0 和 3，包括分界点，二叉叶数恒等式及深度上限均核对过。

每张表在空间两端与谱两端的 $a$、所有有效乘子和尺度均相同。`verify4.check` 调用 `read` 后以同份原始字节的 SHA256 和空间程序的输出核对，同时按 `KT.py` 锁定哈希。整数乘子绝对值均小于 $2^{53}$，尺度 $10^9$，单侧行均非负，`m05,m15,St` 严格正，`D,LD,S4,S4t` 均零。`m=300` 是原坐标的界，新增位系数在空间代码中取零，实际 $V=W$ 由参数传入，`adjacent.upper` 同样显式传入 $W$。零掉的 `m2,m3` 路径与交叉项对哑位真实值全为零。空间盒里的配方参数和切线可以依盒及 $W$ 端点另选，它们都在证明同一个**消元前**空间式的下界。不得把两端消元得到的最优点直接插值。

归一化方面，每个端点的目标贡献是 $-(1+h)^9/8$，总计另有均值为零的 $(9/2)A_e$。固定头位的切片行每端为 $1/2$，公共行每端为 $1/4$。`St` 的期望是
$$
\mathbb E(1+h)^8 as h'-\frac{as}2[(1+a)^8-(1-a)^8]=-\frac{2as}{9}D'.
$$
所以在每个表中心得到的是无条件 $D-\kappa D'$ 下界，$\kappa=2as p_{\rm St}/9$，并不把表中心强行设成驻点。不同 $a$ 中心可以用不同乘子，连接两端时使用同一真实函数的参数轨道。

## 二、四阶帽及局部插值

固定观察点 $x$，噪声样本 $Y$ 各坐标独立，均值 $ax_i$。设 $\xi_i=(Y_i-ax_i)/\sqrt s$。单点直接给
$$
\mathbb E[g(Y)\xi_i]=\sqrt{s}\,x_iD_i h(x)/a,\qquad
\mathbb E\xi_i^4=4/s-3 .
$$
令 $c_i=\widehat g_i$，$d_i$ 取适当符号乘 $|c_i|/\sqrt W$，使各项同向。$T=\sum d_i\xi_i$ 均值零、方差一，且
$$
\mathbb E gT=\sum|c_iD_i h|/K,\quad K=a\sqrt{W/s},\qquad
\mathbb E T^4=3+(4/s-6)\sum d_i^4\le3+(4/s-6)_+(.30)^2/.61 .
$$
逐点选符号无条件化漏洞，因为 $x$ 先固定。取少数符号事件指示 $I$、$\beta=\mathbb E I=(1-|h|)/2$，由 $(I-\beta,T^2-1)$ 和 $(I,IT)$ 两次 Cauchy 得
$$
\mathbb E gT=2|\mathbb E IT|\le2\sqrt{\beta\{\beta+\sqrt{\beta(1-\beta)(K_4-1)}\}}=F_4.
$$
各表 `bound4` 除 $10^6$ 确实上包上述最坏四阶矩。还由 Cauchy 有 $\sum|c_iD_i h|\le Kb$，$b^2=(s/a^2)\|\nabla h\|^2$。故在 `N,W,grad,mix` 所用同一负项中可以取 $\min(b,F_4)$。其中 `mix` 由
$$
2\mathbb E f\sum_i c_iY_iD_i h
=\mathbb E Z[h f+fNh-hNf]
$$
乘入非负权 $1+f$，`W` 是 $f=\pm h$ 的特例，`N` 对应 $f=0$。`grad` 的 $\eta(\eta(h-\tau))_+^2$ 沿边割线非负且不超过两端折点正部之和，故可先取绝对半差再取同一上界。这一步不能替换 `G,C,cut` 中的梯度平方，严核程序也未替换。

偏置局部平方帽沿用 `../second/ReviewFlip.md` 第二节的推导。本次另以其 `ReviewFlip.py` 内 `caps` 的相同算式，把旧中心限制改为这八个有理 $a$，逐一核对低侧六次 Bernstein 控制值与高侧 256 个有理小段，均通过。熵系数按 $2/[s\sum_{j<64}a^{2j}/(2j+1)]$ 取上包，方向无误。`capv` 倍增、对数上界、高侧跨零检查与原严格程序相同。哑位下切片对在真实点满足 $B=0$，各个偏置上界都适用。只要求这些不等式在该点成立，顶点插值使用覆盖整盒的凸函数。

`FourSpace.js` 以 $u=j^2/32768$ 和任意正 $A,B$ 对四阶帽先后作两次算术几何平均放缩，再以 $u^2+(1-2u)\beta$ 上包 $\beta(1-\beta)$。得到
$$
 F_4\le U+R(1-\sigma h),\quad
 U=\frac{K_4-1+B^2u^2}{2AB},\quad
 R=\frac{2(A^2+1)+B(1-2u)}{4A},\quad \sigma=\pm1 .
$$
$A,B$ 取程序产生的正百万分数。逐项恢复分母后恰为 `ceil9` 的 BigInt 式，两个系数分别上取整，因 $1-\sigma h\ge0$ 方向有效。编号零常值 1 来自 $b\le1$。十进制常数用 `dc` 包围，严格证明不要求浮点选择过程最优。

单个点的负线性项为 $-Kd(h)\min(b,F_4)$，$d$ 凸非负。取整盒共用的 $0\le\theta\le1$、$K_+\ge K$ 和仿射上界 $C(h)=c-zh$。以 $-K_+ d[\theta b+(1-\theta)C]$ 作下界。设 $I$ 也表示把盒内坐标独立替换成端点且保持均值时的平均，则
$$
 I(-d C)+d C=-C(Id-d)+z\,\mathrm{Cov}(d,h)\le z\,\mathrm{Cov}(d,h).
$$
本批表所有非零 `mix` 均仅反尾，目标点取值与源点独立，故协方差只需 $\ell\operatorname{Var}h$，其中 $\ell=|p_{W+}-p_{W-}|/2+\sum p_{\rm grad}$。`one` 取 $\operatorname{Var}h\le q^2u_*^2+p^2v_*^2$，省掉 $1-\theta\le1$ 仍保守。由 `adj` 固定同盒同一 $\omega\ge0$ 后，梯度配方分母 $4(c_i+\omega)$ 在顶点逐一验正。`certify` 不会因启发式测试通过而跳过任一个顶点。


## 三、空间多项式和谱

`FourSpace.js` 相对 `../near9/StrictSpace.js` 的其余变化逐项核过。常数部分
$$
 -(1+h)^9/8+s S h(1+h)^8/4
$$
的半二阶导数为 $(-4.5+9sS)(1+h)^7-7sS(1+h)^6$。$S=p_{\rm St}>0$，故按 $-4.5+9sS$ 的正部选盒上端、余项选下端是上界。实际八个 $9sS$ 都小于 1.19。`mid0` 的平方系数给 $(p_{m03}+p_{m13})/16$，`mid1` 为零。两组导数 $P_e,P_o$ 的线性系数误差来自 `scalar.j`，以同一 $E_J$ 覆盖。每项按
$$
 (J+GZ+\eta Z^2+\epsilon)^2
 \le (J+GZ+\eta Z^2)^2+2E_J(|J|+|G|\,|Z|+|\eta|Z^2)+E_J^2
$$
处理，$\eta=(p_{\rm Z2P},0)$。两次配方后四次首项是
$$
 p_{\rm T4}-as p_{\rm Z3A}+\sum_t p_{\rm hg(t)}(2t-3t^2 L)-p_{\rm Z2P}^2/(4p_{m05}).
$$
两半轴用 $Z=\pm t/(1-t)$ 的四次 Bernstein 判据，按 $1,4,6,4,1$ 除系数后向下取 $2^{-24}$ 格。`itst` 中每个整数初值绝对值小于 $2^{51}$，二分相加可精确表示，向下取半仍为下界。`Ball` 的基本运算与 `../second/ReviewFlip.md` 第三节相同。除法验正分母，中心补 $10^{-15}(1+|x|)$、半径放大 $1+10^{-14}$ 可覆盖至多 16 次本地舍入。`up,dn` 再向外补量。分支选择的二进数作为自由参数，切点、乘子、权系数等有理常数均由 `dc` 转换。

固定 $L=3(.61)-2(.30)^2=1.65$ 的 `hg` 可更直接证明。令 $S_j=\sum c_i^j,\ R=(Z^3)_3$，则
$$
 \|R\|^2=6W^3-18WS_4+12S_6\le 6W^3-6LS_4,\qquad
 \langle g_3,R\rangle=\mathbb E[g Z^3-Z^4].
$$
前式由 $S_6\le.09S_4$ 及 $W\ge.61$。$0\le\|g_3+tR\|^2$ 和 $\mathbb E Z^4=3W^2-2S_4$ 直接给两条 `hg` 原式，余谱只有 $U_3$ 系数 1，**无须额外修补**。`verify4.py` 仍保留 $3R_{\rm charge}\delta^2$ 的非负附加扣减，只使结论稍弱。

令 $U,u,E,e$ 依次表示 $g_e,g_o,h_e,h_o$，$q_j$ 表示七个 `adj` 乘子。直接按奇偶分组可得相邻层空间项
$$
 Z[q_0uE+q_1Ue+q_4Ee+(q_2u+q_5e)P_e+(q_3U+q_6E)P_o]
 -UZ^2[a^2q_0+aq_1+sa^2q_2+a^3q_4+sa^3q_5].
$$
最后一个括号来自 $k=1$，因 $g_1=Z$，故剥掉该边时用 $\mathbb E UZ^2$。`point` 中的 `v1,g0,g1` 和标签 `beta` 与之相符。$Ee=[(t_0+t_1)^2-(t_2+t_3)^2]/16$，其误差正是每对半宽平方和乘 $|q_4|/16$ 后并入 $E_1$。

写 $T_k=a^k,J_k=s(k-1)a^k$。余谱 $k\ge2$ 的对角由 `mi0…mi5` 乘 $(1,T_k,J_k,T_k^2,T_kJ_k,J_k^2)$，奇偶对应 $i=k\bmod2$，另在 $k=3$ 加 `hg`。乘 $Z$ 只能跳相邻层，按每个 $k+1$ 元集内的 $k+1$ 项 Cauchy 得
$$
 |\langle g_{k+1}, Z g_k\rangle|\le \sqrt{(k+1)W}\,\|g_k\|\,\|g_{k+1}\|.
$$
边的七维向量按偶、奇序取 $(T_e,T_o,J_e,J_o,T_eT_o,J_eT_o,T_eJ_o)$，设内积为 $z_k$。三对角矩阵的非对角可统一取 $|z_k|\sqrt{(k+1)W}/2$，符号可由逐层反射消去。`path.py` 的平方项、除以 4、$k=2$ 起边和 Schur 递推的取整方向均正确。尾部在 $(K+1)^2a\le K^2$ 后按 $a^k,ka^k,k^2a^k$ 的单调性覆盖，边误差按两条相邻边和扣除。

## 四、参数转移与驻点

设 $y=\sqrt W$，$H=\sum t^2p_{\rm hg(t)}$，
$$
 C=p_{\rm Z2}+p_{\rm Zu}+ap_{\rm ZA}+p_{m10}+ap_{m11}+a^2p_{m13},\quad
 E=9HL-3p_{\rm T4}.
$$
消元前固定同一点，只将参数字段改成两端。梯度线性项 $K=ay/\sqrt s$ 与三对角谱均关于 $y$ 仿射，统一上帽 $K_4$ 也不动。剩余非仿射部分恰为 $-Cy^2+Ey^4-6Hy^6$。半二阶导数 $-C+6EW-90HW^2$ 的非负上界 $M$ 在两端和可能的 $E/(30H)$ 核定。于是空间代价至多 $M(\sqrt{.677}-\sqrt{.61})^2t(1-t)$，用谱端点的线性插值并把总谱质量上包为 $.39$。程序对根号差平方用倒数根号的上界，方向正确。端点都允许 $t=0,1$，按二次式顶点求下界也正确。

令 $f=h'$。在每条边上用 $|D_i(f|f|)|\le(|f|+|f^{(i)}|)|D_i f|$、自伴性和 $af=Nh$ 得
$$
 a\mathbb E|f|^3\le2\mathbb E |f|\|\nabla h\|\|\nabla f\|
 \le 2a\sqrt{UG/(1-a^2)}
$$
其中 $U,G$ 分别上包 $\mathbb E f^2,\mathbb E\|\nabla f\|^2$。设 $A=1+h$，则
$$
 D'''=126[(1+a)^6-(1-a)^6]-252\mathbb E A^6 f^3
 -108\mathbb E A^7f h''-\tfrac92\mathbb E(A^8-128)h'''.
$$
`ode.third` 的三个随机项常数 $32256,13824,576$ 正确。一至三阶谱乘子以及 $k^3a^{2k-2}$ 的极大层均按相邻比首次不超过 1 确定。脚本导入的是 `ode.third`，尽管 `bridge.py` 中存在同名较松版本，两者未混用。

在相邻中心 $l,r$ 间令 $x=(a_*-l)/d,\ y=1-x,\ d=r-l,\ k=\kappa_l,\ q=\kappa_r$。因真实驻点 $D'(a_*)=0$，左中心的 $D-\kappa D'$ 中二阶项系数为 $dx(k+xd/2)$，右中心为 $-dy(q-yd/2)$。左侧泰勒积分逆向，右侧积分核因 $q\ge d$ 非正。绝对误差上界分别为 $Md^2x^2(k/2+xd/6)$ 和 $Md^2y^2(q/2-yd/6)$。用 $A=y(q-yd/2), B=x(k+xd/2)$ 作权重恰消二阶项，$A+B>0$。`Kcheck.bridge` 将 $x$ 等分 96 段，$A$ 和右误差非增，$B$ 和左误差非降，每个方括号先取下界，再乘两端权重取小值，允许方括号为负。`table` 核对 $a,m,w,wh$，`run` 按相邻差正且 $d\le q$ 核定顺序。首表 .88 覆盖左端，末表 .943 右推至 .945。

末段 ODE 也核过。对 $\xi=h''-Lh'+Hh$ 按 $a^{k-2}[k(k-1)-Lka+Ha^2]$ 上包谱范数，$k=1$ 取负指数的较大端点，$k\ge n$ 以 $(n+1)^2u\le n^2$ 后首项上包。由 $A^8h\le A^9/2,\ (A^8-32)^2\le96 A^9+1024$、$-36A^7(f-cA)^2\le0$ 及 $\mathbb E\xi=0$，恢复
$$
 D''-pD'+qD\le R,\quad
 p=16c+L,\quad q=72c^2+9H/2+432/t
$$
及 `verify4.ode` 的 $R$。反向参数 $F(x)=D(a_*-x)$ 满足 $F''+pF'+qF\le R$。$pd+qd^2/2<1$ 保证单位初速度基本解 $G$ 的 $0<G'\le1$。以非负卷积核 $G+\kappa G'$ 积分，$I\le d^2/2+\kappa d$，且程序检验 $q(d^2/2+\kappa d)<1$，故 $b-R(d^2/2+\kappa d)>0$ 时可将这个正数作为驻点下界。最右端只需一阶驻点。更简短的替代在下节。


## 五、K 段后处理的独立复算

以下代码在 `span9` 内以标准 Python 运行。输入空间门槛来自已审核通过的 `FourSpace.js`，脚本本身不验证空间。它对每个中心只在 $W=.677$ 取一个较粗的谱上界，因逐边取绝对值后最大 Rayleigh 商随 $\sqrt W$ 不降，故可覆盖两个端点。八个试上界是 $10^{-4}$ 乘 $(114,220,3,145,1395,84,1,1272)$。对 $k\ge1152$，所有乘子绝对值小于 $10^5$，去除从该边开始的交叉项及更高层非恒定对角项，逐行绝对误差至多 $20\cdot10^5(k+1)^2(.943)^k<10^{-15}$，因为对角含至多五个非常数量，边有七个量且 $\sqrt{(k+1)W}\le k+1$。该界逐层递减，对两条相邻边可统一用起点界。有限段 $T$ 下截到 $10^{-26}$，$J$ 的偏差不超过 $1152\cdot10^{-26}$，每个积的偏差不超过 $2\cdot1152^2\cdot10^{-26}$。每组至多七项，乘 $10^5$ 后再补 $10^{-12}$ 足够。`curr` 是放大 $10^{26}$ 倍并向下舍入的 Schur 主元下界。

固定 $L$ 本身合法，故只扣除 $M\cdot .001746/4$ 和 $.39$ 倍统一谱界。代码逐张验证 `HighK.md` 所列 $b_i$ 向下小数。三阶界的各谱峰至多在 96 层，理由是 $a\le .945$ 时四个相邻比从 96 开始均小于 1。七段每段把 $A,B$ 用 $x+y=1$ 齐次化为二次式，两方括号齐次化为三次式，乘加得到五次式。全部六个系数为正即可证明全段不等式，无需采点。七段中最小的系数除相应 $\binom5i$ 后大于 .0007138。最后一段甚至不需 ODE，$y=\max_{k\ge2} k(k-1)(.945)^{k-2}=36\cdot35(.945)^{34}<185$，又 $\sqrt{1-W}\le5/8$，故
$$
 D''\le 18\cdot128+576\cdot185\cdot(5/8)=68904.
$$
对 $.943\le a_*\le.945$ 的驻点取 $d=a_*-.943$，$D(.943)-\kappa D'(.943)-D(a_*)\le68904(d^2/2+\kappa d)$。由 $\kappa<.0124$ 得 $D(a_*)>1.78$。这一较弱结论已足够，原 ODE 的更好下界另由前节核对。

~~~python
from fractions import Fraction as F
from pathlib import Path
from math import isqrt,comb
import json
from KT import rows
from hashlib import sha256
Q=10**26
wl=F('.61'); wh=F('.677')
cap=[114,220,3,145,1395,84,1,1272]
target=[71337,111737,150584,202942,246088,302313,325842,362984]
dist2=F('.001746')
assert ((wl+wh-dist2)/2)**2<=wl*wh
assert 20*10**5*1153**2*F('.943')**1152<F('1e-15')
def ceil(x):
 return -(-x//1)
def capone(row,v,z):
 if len(row)==4:
  i,b,c,h=row
  name='K_%s_300_610_677'%i
 else:
  i,name,b,c,h=row
 path=Path(name+'.json')
 assert sha256(path.read_bytes()).hexdigest()==h and b==c
 o=json.loads(path.read_bytes())
 p={key:F(value,10**9) for key,value in o['multipliers'].items()}
 a=F(i,1000); s=1-a*a
 assert (o['a'],o['w'],o['wh'],o['m'],o['scale'],o['unit'])==(i,wl*1000,wh*1000,300,10**9,1000)
 assert all(not p[k] for k in p if k.startswith(('cross','Z2B','Z2Q','ZB','ZQ','B','v','Q','S4','LD','D','m2','m3')) and k not in ('m25','m35'))
 assert all(p[k]>=0 for k in p if k.startswith(('cut','N','W','grad','mix','T4','hg')) or k in ('m05','m15','St'))
 assert all(abs(t)<2**53 for t in o['multipliers'].values())
 assert a<=F('.943') and max(map(abs,p.values()))<=10**5
 assert F(o['bound4'],10**6)>=3+(4/s-6)*F('.09')/wl
 # z/10000 is a trial spectral cap.
 R=z*(Q//10000)-Q//10**15
 piv=0
 for k in range(2,1153):
  t=F(a**k*Q//1,Q)
  j=s*(k-1)*t
  diag=sum(p[f'm{k%2}{i}']*v for i,v in enumerate((1,t,j,t*t,t*j,j*j)))
  if k==3:diag+=p['hg0.2']+p['hg0.4']
  curr=R-ceil((diag+F('1e-12'))*Q)
  if k>=3:
   te,to,je,jo=(t,t0,j,j0) if k%2==0 else (t0,t,j0,j)
   edge=sum(p['adj%d'%i]*v for i,v in enumerate((te,to,je,jo,te*to,je*to,te*jo)))
   curr-=ceil((abs(edge)+F('1e-12'))**2*k*wh*Q*Q/(4*piv))
  assert curr>0
  piv,t0,j0=curr,t,j
 assert max(p['m00'],p['m10'])*Q<=R
 H=p['hg0.2']/25+4*p['hg0.4']/25
 E=9*H*(3*wl-F('.18'))-3*p['T4']
 C=p['Z2']+p['Zu']+a*p['ZA']+p['m10']+a*p['m11']+a*a*p['m13']
 W=max(wl,min(wh,E/(30*H))) if H else wl
 M=max(0,-C+6*E*W-90*H*W**2)
 b0=F(b)-F(z,10000)*(1-wl)-dist2*M/4
 print(i,'cap',z,'M',float(M),'b0',float(b0))
 assert b0>F(v,100000)
 return a,2*a*s*p['St']/9,F(v,100000)
assert len(rows)==len(target)==len(cap)==8
pts=[capone(*r) for r in zip(rows,target,cap)]
def mult(a):
 x=max(k*a**(k-1) for k in range(2,97))
 y=max(k*(k-1)*a**(k-2) for k in range(2,97))
 z=max(k*(k-1)*(k-2)*a**(k-3) for k in range(3,97))
 w=max(k**3*a**(2*k-2) for k in range(2,97))
 U=wl+(1-wl)*x*x; G=wl+(1-wl)*w
 assert x>=1 and w>=1
 def ru(y):return F(isqrt(y*10**8//1)+1,10000)
 return ceil(126*((1+a)**6-(1-a)**6)+32256*ru(U*G/(1-a*a))+13824*y*ru(U*(1-wl))+576*z*ru(1-wl))
def pair(l,r):
 a,k,b=l
 h,q,c=r
 d=h-a
 assert 0<d<=q and k>0
 M=mult(h)
 # Homogenize x+y=1. Entry i is coefficient of x^i y^(n-i).
 A=[q-d/2,q,0];B=[0,k,k+d/2]
 V=[comb(3,i)*(b-F('.01')) for i in range(4)]
 W=[comb(3,i)*(c-F('.01')) for i in range(4)]
 V[2]-=M*d*d*k/2; V[3]-=M*d*d*(k/2+d/6)
 W[0]-=M*d*d*(q/2-d/6); W[1]-=M*d*d*q/2
 Z=[F(0)]*6
 for i in range(3):
  for j in range(4):Z[i+j]+=A[i]*V[j]+B[i]*W[j]
 assert min(Z)>0
 print(M,min(float(y/comb(5,i)) for i,y in enumerate(Z)))
for a,b in zip(pts,pts[1:]):pair(a,b)
a,k,b=pts[-1]
assert pts[0][0]==F('.88') and a==F('.943')
assert k<F('.0124') and b>F('3.629')
assert 36*35*F('.945')**34<185
assert F('3.629')-68904*(F('.000002')+F('.0000248'))>F('1.78')
print('PASS')
~~~


## 附页　HighL 低 $W$ 组的复核

冻结版 `HighL.md`、`Lcheck.py`、`LT.py` 的 SHA256 前十六位分别为 734E6763960E2FD0、0A92163070DD4A1F、CC7EC7C42F2141EC。单独运行 `python -B Lcheck.py --space`，15 表 30 棵树共 113231 叶，与 `L.log` 全部相符。14 个相邻区间的最小加权余量约 .0000800462857，在 $.890\sim.895$，末段下界约 1.09817095。固定中心的共用代码与上文相同，真实 $W$ 改为 $[.52,.61]$，$L=1.38$，$K_4$ 使用 $.52$ 分母。15 组偏置标量比较另验通过，所有非零 `mix` 仍仅反尾。和 K 合并，**$m\le.30,\ W\in[.52,.677],\ a\in[.88,.945],\ D'=0$ 蕴含 $D>.01$**。

**新三阶估计。** 由于两个泰勒余项的定向积分核均非正，足以给 $D'''\ge-M$。令 $F=(h')_+$，$A=1+h$。每条边按 $A_+\ge A_-$ 排列，$F_+$ 指同一端点，不需 $F_+\ge F_-$。将
$$
 A_+^6F_+^2-A_-^6F_-^2
 =(A_+^6-A_-^6)F_+^2+A_-^6(F_+^2-F_-^2)
$$
分别用均值定理及正部的 Lipschitz 性，再乘 $(h_+-h_-)/4$。第一项高端值以两端非负值的和控制，第二项用 $A_-^6F_+\le A_+^6F_+$，故两端平均后
$$
 a\mathbb E A^6 F^3\le 12\mathbb E A^5 F^2\|\nabla h\|^2
 +2\mathbb E A^6 F\|\nabla h\|\|\nabla h'\|.
$$
利用偏 Parseval，第一项所需 $\max A^6(2-A)$ 在 $A=12/7$，第二项所需 $\max A^{13}(2-A)$ 在 $A=13/7$。除以 $a$ 后的系数与 `minus_third` 完全相符，比较函数本身的三阶导数非负可舍去。原程序对每段取 12 个右端上界，右侧按反序积分，192 段与它们对齐。左右累积损失在各自积分长度上均非降，`lower` 可延伸至整个小段。

**附加独立复算。** 采用第五节的单一谱界及 Schur 实现，低段的试上界按 `LT.rows` 顺序取 $10^{-4}$ 乘
$$
 (61,16,15,40,30,12,19,775,712,73,48,54,109,404,1232).
$$
$\delta^2$ 的上界改为 $.003591$。以 $10^{-5}$ 向下取整的 15 个中心下界分子为
$$
 (24150,30368,24873,30436,30080,41356,44488,58755,68870,106137,117154,145292,154070,174716,188367).
$$
下方代码接在第五节代码之后运行，复用其中的谱检查和常数扣减函数。各相邻表仅等分 8 小段，各小段内将左右括号中的积分写成小段端点累积值与该小段三次原函数之和。设小段为 $[x,y]$，局部坐标 $v+w=1$，原来的 $t=xv+yw$。按齐次五次式的 $v^{5-j}w^j$ 系数检查。全部小段的最小 Bernstein 控制值大于 .00013876。

末段可对 K、L 共用更短的一阶积分。设 $\xi=h''-24h'$，$a\in[.943,.945]$。一次层乘子为 $-24$，其余绝对值小于 90，代码检查至 96，之后用递减的 $k^2(.945)^{k-2}$。故 $\|\xi\|_2^2\le .52\cdot24^2+.48\cdot90^2<65^2$。因 $\mathbb E\xi=0$，$A^8$ 可中心化减 128，于是
$$
 D''-24D'\le18\cdot128+576\cdot65<40000.
$$
将 $(e^{-24a}D')'$ 从 $x$ 积分到驻点 $a_*$，得 $-D'(x)\le40000(a_*-x)$。两张末表 $\kappa<.0124$，末段扣减不超过 $40000(.002^2/2+.0124\cdot.002)=1.072$，故 L 末段 $D>.80$。

~~~python
from LT import rows
wl=F('.52'); wh=F('.61'); dist2=F('.003591')
assert ((wl+wh-dist2)/2)**2<=wl*wh
cap=[61,16,15,40,30,12,19,775,712,73,48,54,109,404,1232]
target=[24150,30368,24873,30436,30080,41356,44488,58755,68870,106137,117154,145292,154070,174716,188367]
assert len(rows)==len(target)==len(cap)==15
pts=[capone(*r) for r in zip(rows,target,cap)]

def mult(a):
 x=max(k*a**(k-1) for k in range(2,97))
 y=max(k*(k-1)*a**(k-2) for k in range(2,97))
 z=max(k*(k-1)*(k-2)*a**(k-3) for k in range(3,97))
 w=max(k**3*a**(2*k-2) for k in range(2,97))
 U=wl+(1-wl)*x*x; G=wl+(1-wl)*w
 assert x>=1 and w>=1
 def ru(y):return F(isqrt(y*10**8//1)+1,10000)
 J=12*a*(F(12,7)**6*F(2,7))*U/(1-a*a)+2*ru(F(13,7)**13/7*U*G/(1-a*a))
 return ceil(252*J+13824*y*ru(U*(1-wl))+576*z*ru(1-wl))
def pair(l,r):
 a,k,b=l
 h,q,c=r
 d=h-a
 assert 0<d<=q and k>0
 n=8
 T=[F(i,n) for i in range(n+1)]
 m=[mult(a+d*u) for u in T[1:]]
 def e(x):return d*d*x*x*(k/2+x*d/6)
 def f(x):return d*d*(1-x)**2*(q/2-(1-x)*d/6)
 def add(z,t):
  return [x+y for x,y in zip(z,t)]
 def mul(z,t):
  v=[F(0)]*(len(z)+len(t)-1)
  for i,x in enumerate(z):
   for j,y in enumerate(t):v[i+j]+=x*y
  return v
 l=[]
 for i,(x,y) in enumerate(zip(T,T[1:])):
  E=b-F('.01')-sum(m[j]*(e(T[j+1])-e(T[j])) for j in range(i))+m[i]*e(x)
  F0=c-F('.01')-sum(m[j]*(f(T[j])-f(T[j+1])) for j in range(i+1,n))+m[i]*f(y)
  V=[comb(3,j)*E for j in range(4)]
  W=[comb(3,j)*F0 for j in range(4)]
  X=[x,y];Y=[1-x,1-y]
  A=mul(Y,[q-z*d/2 for z in Y]);B=mul(X,[k+z*d/2 for z in X])
  V=add(V,mul(mul(X,X),[-m[i]*d*d*(k/2+z*d/6) for z in X]))
  W=add(W,mul(mul(Y,Y),[-m[i]*d*d*(q/2-z*d/6) for z in Y]))
  Z=add(mul(A,V),mul(B,W))
  l.append(min(z/comb(5,j) for j,z in enumerate(Z)))
 print(a,float(min(l)))
 assert min(l)>0
for a,b in zip(pts,pts[1:]):pair(a,b)
a,k,b=pts[-1]
assert pts[0][0]==F('.88') and a==F('.943')
assert k<F('.0124') and b>F('1.88')
x=F('.943'); u=F('.945')
assert max(k*u**(k-2)*max(abs(k-1-24*u),abs(k-1-24*x)) for k in range(2,97))<90
assert u**94*96**2<90 and u*97**2<96**2
assert F('.52')*24**2+F('.48')*90**2<65**2
print('PASS')
~~~

