# S85 独立复核附录

**结论通过。** 任意有限维平衡符号函数在 $m\le.30,\ W\in[.61,.677],\ a\in[.85,.88]$ 下，若 $D_9'(a)=0$ 则 $D_9(a)=256\Delta_9(a)>.01$。三、四阶矩新界无需单调性、二阶条件或额外分布假设。这里的无条件中心界是 $D_9-\kappa D_9'$ 的下界，$D_9$ 本身只在驻点取得所述结论。与 K 在 $.88$ 接合，未延伸到 $W<.61$。

## 条件期望与全局平均

令 $s=1-a^2,\ K=a\sqrt{W/s},\ c_i=\widehat g_i$，新增哑位不计入原坐标。固定观察点 $y$，独立噪声 $\xi_i$ 的均值是 $ay_i$，记条件期望为 $\mathbb E_y$。令 $d_i=|c_i|/\sqrt W$，选择符号 $\epsilon_i$，使
$$
 T=\sum_i\epsilon_i d_i(\xi_i-ay_i)/\sqrt s,\qquad
 |\mathbb E_y g(\xi)T|=\sum_i|c_iD_i h(y)|/K .
$$
这是因为第 $i$ 个标准化投影等于 $\sqrt s\, y_iD_i h(y)/a$。再同步翻转所有符号，使少数输出事件 $I$ 满足 $x=\mathbb E_y IT\ge0$。有 $2x=|\mathbb E_y gT|$。符号只依赖固定的 $y$，故独立性保留。$\mathbb E_yT=0,\ \mathbb E_yT^2=1$，且
$$
 |\mathbb E_yT^3|\le2a\sum_i d_i^3/\sqrt s\le2a(.30)/\sqrt{.61s}\le H,\quad
 \mathbb E_yT^4\le3+(4/s-6)_+(.30)^2/.61\le Q.
$$
对 $\beta=(1-|h|)/2$，由 $\mathbb E_y I(T-q)^2\ge0$ 及 $\operatorname{Var}_y(T^2+pT)\le Q-1+p^2+2pH=\sigma$ 得
$$
 (2q+p)x\le\beta(1+q^2)+\sqrt{\sigma\beta(1-\beta)} .
$$
取 $p\ge0,\ q,D>0$，以 $\sigma/D+D[\beta_0^2+(1-2\beta_0)\beta]$ 上包两倍根号，即得 `AdjFour.md` 中的 $R,U$。故每条直线 $C=U+R(1\pm h)$ 都**逐点**上包 $2x$。令 $b_*=\min(b,1,\min C)$。获得的是 $\sum_i|c_iD_i h|\le K b_*$，没有推出 $b\le C$。

六表只在 `W+,grad` 使用新界，`N,mix` 乘子全零。设 $Z=\sum c_i y_i$，$R_t=(\eta(h-t))_+$。顶点均匀平均满足
$$
 \mathbb E Z(h+h^2/2)=\mathbb E(1+h)\sum_i c_i y_iD_i h\le K\mathbb E(1+h)b_*,
 \qquad
 \mathbb E Z\eta R_t^2\le 2K\mathbb E R_t b_* .
$$
第一式用半差分两端平均，第二式用每条边的割线绝对值至多两端 $R_t$ 之和。两式均只在**全局平均后**使用。空间核对原表达式加乘子求逐点下界，之后取平均用这两式扣除，未强制每个空间点单独满足行约束。负线性项 $-K d b_*$ 中 $d\ge0$，可用同盒固定的 $\theta b+(1-\theta)C$ 替代 $b_*$，协方差误差仍依 `KAudit.md` 第二节。平方项始终用原 $b^2$。

## 程序与接合

`SkewSpace.js` 与 `FourSpace.js` 的差异仅是支撑线和矩参数检查。`verifyskew.py` 检验同一表的 $H,Q$，二者在整个 $W$ 区间冻结。提取原程序生成的 768 组整数参数，以独立分数式逐一核对 $R,U$ 向上取整到 $10^{-9}$ 均正确，且其整数和小于 $2^{53}$。$R$ 的系数 $1\pm h$ 非负，故分别向上取整安全。浮点根号只用于选择有理参数。各表原偏置局部标量界亦按 `KAudit.md` 的方法复核通过。

源目录与 `Proof9` 副本的 22 个文件均匹配 `flipplus/S85.sha256`（清单哈希前缀 `C14FB6E7EB93C7F2`）。用 `Scheck.readpoint` 启用完整空间检查，六张新表的 12 棵树共 31877 叶，全部通过。接入前次已审的 K880，将末表下界向下换成 $.71337$，按 `kc.bridge` 复算六段后最小加权余量仍大于 $.0004204176$。未重复运行 K、L 空间树。
