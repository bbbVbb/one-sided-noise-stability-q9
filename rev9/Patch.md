# 双变量指数矩补段

沿用 ../near9/Near9.md 第 1、2、5、6 节的记号与证明。若 $.15\le\delta\le.18$ 且 $.28\le a\le.32$，则
$$
 \Delta_9\ge \frac{\delta(1-a)}{51200}\ge \frac{\delta r(1-r)}{102400}.
$$

同目录 Level.md 和 level.py 给出 $w_1(b)<.4285\delta$，其中 $b$ 是任一均值为 $\delta$ 的指示函数。故 near9mix 的方案可将 $A$ 从 $.50$ 换成 $.430$。其余参数不变，用 $\Phi=e^{8(K-1)-10H}$ 和 $Z=[\delta+(1-2\delta)e^{-8r}+\delta e^{-18r}]^{1/r}$，其中 $\mathbb E\Phi\le Z$ 由正向超收缩的指数极限及 $\mathbb Ekl\ge0$ 得出。程序中的 L0 因此按千倍尺度在 $r(1-a)(u_K+u_H)$ 项使用 430，距离端点取 15 和 18。关于 $\delta$ 的凸性、$Z$ 随 $a$ 递增、指数上下取整及空间 Bernstein 验证均与 near9mix 相同。核验后 $\mathbb EF=-512\Delta_9\le-\delta(1-a)/100$。

在本目录运行 python -B -O level.py 和 python -B -O patch.py，后者读取相邻 patch_table.json 并导入 ../near9 下的 near9mix.py、near9.py、near9plus.py。两段参数以 $.30$ 为交点，1545 个空间叶片均通过。无需这些依赖的其他表格。
