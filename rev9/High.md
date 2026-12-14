# 九阶近单坐标区的高相关证明

## 结论

在均匀有限符号立方体上，$f$ 是平衡指示函数。将一个坐标定向后令 $m=\widehat{(2f-1)}(\{1\})$，$d=(1-m)/2$，$a$ 是噪声相关参数，$r=a^2$，$p=(1-a)/2$，$q=(1+a)/2$，$S=p^9+q^9$。若 $.15\le d\le .20$ 且 $.93\le a\le1$，则
$$
 \Delta_9=S/2-\mathbb E(T_a f)^9\ \ge\ c\,d(1-a)/2.
$$
常数 $c$ 可按下表取值。各区间是闭区间，交点两者都成立。

| $a$ | $c$ |
|---|---:|
| $[.930,.935]$ | $1/250$ |
| $[.935,.940]$ | $1/40$ |
| $[.940,.960]$ | $1/16$ |
| $[.960,1]$ | $1/5$ |

无须假设第一坐标有最大影响或函数单调。特别地，整个区间上 $\Delta_9\ge dr(1-r)/1000$。仅需同目录的 level.py、high.py，各用标准库运行一次，证明见 Level.md 及本说明。Python 命令为 python -B -O level.py 和 python -B -O high.py。

## 两片和中心化

写 $f_-=k,\ f_+=1-l$，则 $\mathbb E k=\mathbb E l=d$。令 $K=T_a k,H=T_a l$，其中 $T_a$ 作用于其余坐标。记
$$
 F(K,H)=(p(1-H)+qK)^9+(q(1-H)+pK)^9-S .
$$
于是 $\mathbb E F=-2\Delta_9$。在整个正方形上 $F_{KH}\le0$，且 $F(0,0)=0$，故
$$
 F(K,H)\le F(K,0)+F(0,H)
 =F_K(K)+F_H(H)+(2-S)K-SH ,
$$
其中下标 $K,H$ 表示两片的中心化函数
$$
 F_K(X)=(p+qX)^9+(q+pX)^9-S-X(2-S),\qquad
 F_H(X)=S((1-X)^9-1+X).
$$
两者在 $0,1$ 均为零。被分离的线性项合计期望为 $2(1-S)d$。

任取一片，$b=k$ 或 $l$，$X=T_a b$。记 $U=\mathbb E[(X-b)(X+b(1-r))]$ 的上界为 $U_*$。由 Walsh 逐层展开，$X^2-rbX$ 的期望中第 $j$ 层系数为 $a^j(a^j-r)$，$j\ge2$ 时非正。故由 Level.md，
$$
 U=\mathbb E[X^2-rbX]-(1-r)d\le
 U_*=(1-r)(d^2-d)+.4285\,r(1-a)d.
$$

## 正移位与反向超收缩

本节给出两种指数用到的推导。令 $\mathcal L$ 为 Walsh 次数算子，$u(t)=T_{e^{-t}}u(0)$ 且 $u(0)>0$。记 $\mathcal E(v,w)=\mathbb E v\mathcal L w=\frac14\sum_i\mathbb E[(v-v^{(i)})(w-w^{(i)})]$，其中上标表示翻转一位。有
$$
 \operatorname{Ent}(w^2)\le2\mathcal E(w,w),
 \qquad \operatorname{Ent}(Y)=\mathbb E(Y\log Y)-\mathbb E Y\log\mathbb E Y.
$$
这里仅需正 $w$。单坐标情形按齐次性取 $w=z,1$，差的两倍为
$$
 G(z)=(z-1)^2-z^2\log z^2+(z^2+1)\log((1+z^2)/2).
$$
有 $G(1)=G'(1)=0,\ G''(z)=2(\log v+1/v-1)\ge0$，$v=(1+z^2)/(2z^2)$。一般情形用熵的链式分解和凸性逐坐标张量化。具体地，对独立的两组坐标，$\operatorname{Ent}(Y)=\mathbb E_1\operatorname{Ent}_2(Y)+\operatorname{Ent}_1(\mathbb E_2Y)\le\mathbb E_1\operatorname{Ent}_2(Y)+\mathbb E_2\operatorname{Ent}_1(Y)$。凸性由二阶变分 $\mathbb E(Z^2/Y)-(\mathbb E Z)^2/\mathbb E Y\ge0$ 得到。

取 $s(t)=1+(s(0)-1)e^{2t}<1$，此处使用的两条轨道都避开零。对正数 $x,y$，把 $v^{s/2-1}$ 从两者较小者积分至较大者并用 Cauchy，得
$$
 (x^{s/2}-y^{s/2})^2
 \le \frac{s^2}{4(s-1)}(x-y)(x^{s-1}-y^{s-1}).
$$
由于 $s'=2(s-1)<0$，先用熵上界，再用此式，
$$
 \frac{d}{dt}\log\left(\mathbb E u(t)^{s(t)}\right)^{1/s(t)}
 =\frac{s'\operatorname{Ent}(u^s)/s^2-\mathcal E(u^{s-1},u)}
 {\mathbb E u^s}\ge0 .
$$

令 $t$ 从 $0$ 走到 $-\log a$。对 $K$ 片取 $u(0)=1-25k/26$，$s(0)=1-2r$，终值 $s=-1$。取负次幂时不等式反向。对 $H$ 片取 $u(0)=(1+1023l)/1024$，$s(0)=1-r/2$，终值 $s=1/2$。两片分别给出
$$
 \mathbb E\frac{26}{26-25K}\le N_K(1/(2r-1)),\qquad
 \mathbb E\sqrt{(1+1023H)/1024}\ge N_H(1/(2-r)),
$$
其中变量 $z>0$ 是幂平均指数的倒数，
$$
 N_K(z)=26\big[d+(1-d)(1/26)^{1/z}\big]^z,\qquad
 N_H(z)=\big[d+(1-d)(1/32)^{1/z}\big]^z.
$$
在 $a=1$ 两者直接成立。扣除端点连线，记
$$
 Z_K(X)=-\frac{625X(1-X)}{26-25X},\qquad
 Z_H(X)=\frac{1+31X}{32}-\sqrt{\frac{1+1023X}{1024}} .
$$
于是
$$
 \mathbb E Z_K(K)\le P_K=N_K(1/(2r-1))-1-25d,\qquad
 \mathbb E Z_H(H)\le P_H=(1+31d)/32-N_H(1/(2-r)).
$$

## 点态表与期望

high.py 的 table 每行按 $10^8$ 缩放。键是 $1000a$，每相邻两键按 $a$ 线性插值。前五项给 $K$ 片，后五项给 $H$ 片，顺序均为 $\alpha,\beta,\gamma,\eta,\zeta$，其中 $\eta,\zeta\ge0$。对 $b\in\{0,1\}$、$X\in[0,1]$ 分别验
$$
 F_j(X)\le M_j(b,X)=
 \alpha_j(1-b)+\beta_j b+\gamma_j(X-b)+
 \eta_j(X-b)(X+b(1-r))+\zeta_j Z_j(X),\qquad j=K,H .
$$
$K$ 片乘 $26-25X>0$，$H$ 片代入 $X=t(2+31t)/33$，$0\le t\le1$，此时 $\sqrt{1+1023X}=1+31t$。两者在空间变量的次数分别至多 $10,18$。关于 $a$ 次数至多 $8$，因 $F_j$ 关于 $a$ 为偶多项式且次数至多九。

因 $\mathbb E(X-b)=0$，只需验证
$$
 2(1-S)d + \sum_{j=K,H}
 \left[(1-d)\alpha_j+d\beta_j+\eta_j U_*+\zeta_j P_j\right]
 +c(1-a)d\le0.
$$
$U_*$ 关于 $d$ 凸。$N_K$ 的外层幂 $1/(2r-1)\ge1$，$N_H$ 的外层幂 $1/(2-r)\le1$，故两个 $P_j$ 也关于 $d$ 凸。只需验 $d=.15,.20$。

## 幂平均插值与舍入

对任意正 $Y$，$(\mathbb E Y^{1/z})^z$ 关于 $z>0$ 对数凸，故凸。直接对 $z=\lambda z_1+(1-\lambda)z_2$，把 $Y^{1/z}$ 拆成 $Y^{1/z_i}$ 的幂，权重为 $\lambda z_1/z$ 和 $(1-\lambda)z_2/z$，应用 Hölder 即得。因此每段 $[a_0,a_1]$ 可作如下单向替换。

* $K$ 片令 $u=1/(2a_0^2-1),v=1/(2a_1^2-1)$，$v\le z\le u$。用连接 $N_K(v),N_K(u)$ 上界的弦在 $z=1/(2r-1)$ 给上界。
* $H$ 片令 $v=1/(2-a_1^2),w=v+1/4096$，$z=1/(2-r)\le v$。用 $N_H(v)$ 下界与 $N_H(w)$ 上界的弦向左延伸到 $z$ 给下界。因延伸式中 $N_H(v)$ 系数大于等于一，$N_H(w)$ 系数非正，舍入保持方向。

power 函数对 $0<y\le1,u>0$ 的 $y^u$ 使用 $2^{-96}$ 网格。求上界时底数上取、指数下取、逐次开方和相乘均上取，求下界相反。向上整平方根用 $\lceil\sqrt n\rceil=1+\lfloor\sqrt{n-1}\rfloor$。嵌套幂的外层对输入递增，$z=1$ 直接精确求值。由此替换后，期望不等式左端取负，乘 $(2r-1)(2-r)>0$，所得是 $a$ 的至多十二次多项式。

## 完整区间验证

程序的 project 对次数至多 $n$ 的 $P$，从 $i/n$ 的 $n+1$ 个值算出
$$ n!(1+t)^n P\big(t/(1+t)\big) $$
的系数。这是 Lagrange 插值，lagrange 逐单项式检查了变换矩阵。区间先线性缩放至 $[0,1]$，系数全非负即充分，右端由连续性包括。若未决，则令齐次式为 $B(s,t)=\sum y_i s^{n-i}t^i$，分别用 $B(2+t,t)$ 和 $B(1,1+2t)$ 检查两半。空间证书先清公共正分母，对两个变量逐轴变换，逐个 $a$ 方向系数检验空间变量的非负性。期望证书直接对每段做一次变换。所有检验均用整数或有理数，任何未决或深度超限直接报错。

运行结果共 14 段、4594 个空间叶片、28 个期望叶片。对 $a=1$，原矩差亦直接为零。

