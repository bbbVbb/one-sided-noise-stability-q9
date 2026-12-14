# 九阶驻点的条件分带证书

设 $f$ 为有限维均匀符号立方体上的平衡指示函数，$g=2f-1$，$m=\max_i|\widehat g_i|$，$d=(1-m)/2$，$w=\|P_1g\|_2^2$。记 $a$ 为噪声相关参数，$p=(1-a)/2$，$q=(1+a)/2$，$D(a)=256[(p^9+q^9)/2-\mathbb E(T_a f)^9]$。本表的 133 个闭盒覆盖整个区域
$
 .30\le m\le.40,\qquad .52\le w\le.65,\qquad .42\le a\le.945.
$
在此区域内证明
$$
 D'(a)=0\quad\Longrightarrow\quad D(a)\ge1/1000 .
$$
每行 $[d_-,d_+,w_-,w_+,I]$ 代表密度区间 $[d_-,d_+]/1000$、一级能量区间 $[w_-,w_+]/1000$ 与相关区间组 $I/10000$ 的直积。密度上下限换成 $m$ 时顺序反转。该结论单独使用时只排除具有过低值的驻点，直接界或两端界需另行补齐。

沿用 nearjoint/NearJoint.md、Projection55.md、Projection50.md 和 Adjacent40.md 的双片点式、梯度上界、空间及谱矩阵的推导，另用 orbitplus/Block.md 处理块三对角矩阵和尾部。输入数据的向量下标、刻度和插值方式与 Adjacent40.md 相同。下述差异允许使用这里的参数区域。

1. 指示函数切片 $b$ 的质量为 $d$，由 $\sum_{j\ {\rm odd}}w_j(b)=\mathbb E(b(X)-b(-X))^2/4\le d/2$ 直接给出 $w_1(b)\le d/2$，无需 $m\ge.40$。本表所有 $a\ge.42$ 均可用 $a\ge.4$ 的局部梯度帽。
2. 沿用 $L=P_1(k-l)$，$W=w-(1-2d)^2=\mathbb E L^2$，在每一行中固定 $w\in[A,B]$ 及 $d\in[s,t]$。令 $b_*=(1-2s)^2,\ u=A-b_*,\ v=B-(1-2t)^2$。核验 $0<u<v$，特别地 $u\le W\le v$。以 $v$ 为 Adjacent40.md 中的相邻层谱上界 $W_*$。价格对 $W$ 仿射，故在两个端值 $W=A-(1-2d)^2,\ B-(1-2d)^2$ 上检验。两者都对整个密度区间成立。$a,d$ 的双三次 Bernstein 验证不变。
3. 全表只用模式 1，允许非负乘子 $z_{85}$，其点式 $L^4$ 的价格上界为 $3v^2$，因为 $\mathbb E L^4\le3W^2\le3v^2$。记 $M=\mathbb E L^4$、$V=\|P_3 L^3\|_2^2$、$S_j=\sum_i b_i^j$，其中 $L=\sum_i b_i X_i$。各个 $b_i$ 的绝对值至多 $m$，因为它们正是除最大一次系数以外的原函数 $g$ 的一次系数，至多差符号。故 $S_6\le\min(W,b_*)S_4$。由
$$
M=3W^2-2S_4,\qquad V=6W^3-18WS_4+12S_6
$$
可取 $C=\max(3u,9u-6b_*)$。事实上 $9W-6\min(W,b_*)=\max(3W,9W-6b_*)\ge C$，于是 $V\le6W^3-2CS_4=CM+F(W)$，其中 $F(W)=6W^3-3CW^2$。令 $\alpha=(F(v)-F(u))/(v-u)$，$c=(3C-18u)_+$。因 $F''(W)+2c\ge0$，函数 $F(W)+cW^2$ 不超过端点弦，因此
$$
F(W)\le F(u)+\alpha(W-u)+c(W-u)(v-W)
\le \alpha W+\beta,\quad \beta=F(u)-\alpha u+c(v-u)^2/4 .
$$
这正是 verify40.py 中 constants 的 mode=1 分支。其余 Cauchy 项、相邻层和期望价格照用原推导。

## 核验

在本目录中以启用断言并装有 NumPy 的 Python 执行 python -B verify30.py。需要本目录的 verify30.py、table30.json、cover30.json，以及同轮 nearjoint/verify40.py、nearjoint/verify55.py、orbitplus/block.py。只调用 verify40.py 的逐行 check，替换其原区域专用主入口。先逐行验算原始整数证书，然后抽取所有密度和能量端点，在每一小闭格内合并覆盖它的全部相关闭区间，重新得到覆盖表并与 cover30.json 逐项比对。程序另行验证密度、一级能量的两端以及每小格均覆盖 $[.42,.945]$。密度的切点为 $.300,.325,.350$，一级能量的切点为 $.520,.565,.600,.650$。求解过程的浮点结果不属于证明。
