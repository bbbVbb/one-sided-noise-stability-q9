# 一次质量的独立余弦积分校验

本文件不参与两切片检查。它给出一个较弱的独立估计，适用于任意有限立方体符号函数，验证器为同目录 Ceiling.py。

记一次投影为 \(L\)，最大单点系数绝对值为 \(m\)，一次投影质量为 \(w\)。若 \(m\le b=.2001\)，则 \(w<W=.6699\)。否则取 \(X=L\sqrt{W/w}\)。它是方差 \(W\) 的均匀独立符号和，各系数绝对值 \(c_i\le b\)，并且 \(\mathbb E |X|\ge\mathbb E gX=\sqrt{Ww}\ge W\)。

令 \(p=W/b^2,\ \rho=3/2\)。由绝对值积分恒等式
\[
 \mathbb E|X|=\frac2\pi\int_0^\infty \frac{1-\prod_i\cos(c_i t)}{t^2}\,dt.
\]
该恒等式可以写 \(1/t^2=\int_0^\infty v e^{-vt}dv\) 后交换非负积分并直接计算得到。零系数可以忽略。

## 中心项

函数 \(\log(\cos x)/x^2\) 在正半周期 \(0<x<\pi/2\) 上递减。事实上 \(x\tan x+2\log\cos x\) 导数 \(x\sec^2x-\tan x\ge0\)。故当 \(t\le\rho/b\) 时，\(\prod_i\cos(c_i t)\ge \cos(bt)^p\)。令
\[
 R(y)=\sum_{j=0}^5\frac{(-1)^j y^j}{(2j)!},\quad
 d=(18-p)/2,\quad
 P(y)=R(y)^{18}\sum_{j=0}^5\frac{d(d+1)\cdots(d+j-1)}{j!}(1-R(y)^2)^j.
\]
在 \(0\le x\le\rho\) 上，交错级数给 \(\cos x\ge R(x^2)\)，程序核对 \(0<R(x^2)\le1\)。以非负项截断 \((1-u)^{-d}\) 得 \(\cos(x)^p\ge P(x^2)\)。在 \(\rho/b\le t\le\pi/(2b)\) 上，所有余弦非负。对 \(t>\rho/b\) 先计入常数一的积分，剩余高频只需估计负旁瓣。于是中心项上界为
\[
 \frac{2b}\pi\left(\frac1\rho-\sum_{j\ge1}[y^j]P\,\frac{\rho^{2j-1}}{2j-1}\right).
\]

## 旁瓣项

对 \(t\ge\pi/(2b)\)，取权 \(c_i^2/W\) 使用加权算术几何平均不等式。只需逐个 \(0<c\le b\) 估
\[
 \frac2\pi\int_{\pi/(2b)}^\infty \frac{|\cos(ct)|^{W/c^2}}{t^2}\,dt.
\]
到 \(\pi/(2c)\) 为止，由 \(\cos x\le e^{-x^2/2}\) 得上界 \(4b e^{-p\pi^2/8}/\pi^2\)。以后每段令 \(s=ct-k\pi\) 取值于 \([-\pi/2,\pi/2]\)，\(k\ge1\)。把分母在正负 \(s\) 处平均，使用
\[
 \frac{1+y^2}{(1-y^2)^2}\le1+\frac{44}9 y^2,\qquad |y|\le1/2,
\]
其中 \(y=s/(k\pi)\)。该式由将左边视为 \(y^2\) 的凸函数并取端点弦得到。把高斯上界积分扩至整个实轴，得到各段总和不大于
\[
 \frac{2b^2}\pi\sqrt{\frac{2\pi}{W}}
 \left(\frac{\zeta(2)}{\pi^2}+\frac{44\zeta(4)}{9p\pi^4}\right).
\]
程序用前 60 项加积分尾界估计两个级数，用反正切交错级数和 Machin 公式封闭圆周率。三项合计小于 \(.669604536757<W\)，矛盾。

