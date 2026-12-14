# Adjacent constraints and exact even moments through order eight

The two certificates here retain all constraints tested in [Counter](Counter.md) and additionally fix the sixth and eighth moments of the linear form. They are **obstructions to a relaxation**, with no claim of Boolean realizability. Both are excluded by the degree-two projection in §3, using only fourth-degree spatial rows.

## 1. Rational results

Take $a=13/20$. For each row in the table the verifier checks exact rational masses, all seven adjacent-level constraints, the baseline and lifted constraints listed in Counter, the pure cubic projection with exact norm, both continuous families of hinge inequalities, and the specified even moments through degree eight.

| input | pair count | $m$ approximately | $w$ approximately | upper bound on $256\Delta_9$ |
|---|---:|---:|---:|---:|
| Oct128.json | 91 | .2087884563 | .6381545251 | $-.002884163$ |
| Oct244.json | 93 | .1521770002 | .6373842681 | $-.008488255$ |

This is a fixed-parameter primal test. The spectrum is supported in degrees 1 to 32. The variables $B_n$ of [Adjacent](../high/joint/Adjacent.md) are supplied for $2\le n\le17$ and set to zero for $n\ge18$. The seven equalities and the required bounds on $B_n^2$ use the same variables. The additional identity $\sum B_n=0$ is not part of these seven rows, and the supplied variables do not satisfy it. Similarly the full degree-two and degree-four projections and the tenth moment from Swap (`../swap/Swap.md`) are not imposed. Both witnesses fail those further tests.

Run in this directory, with assertions enabled.

~~~text
python -B oct.py 128
python -B oct.py 244
~~~

The only files needed are oct.py and the two indicated JSON inputs. The two logs are oct.log and oct244.log. The verifier uses the same rational reconstruction as [Counter](Counter.md), now with 40 null variables and two further equalities. It uses no search library.

## 2. Realizable first coefficients

Let $(N,Z)$ be $(128,11)$ or $(244,12)$. Start with the sign of
$$
 3X_0+\sum_{i=1}^N X_i,
$$
which cannot vanish by parity. On $Z$ additional independent signs override the answer by $+1$ if they are all positive, and by $-1$ if they are all negative. This produces a monotone balanced odd function. Put $\alpha=1-2^{1-Z}$. Its first coefficients are
$$
 m=\frac{\alpha}{2^N}\sum_{j=-1}^1\binom{N}{N/2+j},\qquad
 b=\frac{\alpha}{2^{N-1}}\binom{N-1}{N/2+1}
 \quad\text{($N$ times)},\qquad
 2^{1-Z}\quad\text{($Z$ times)}.
$$
Indeed the first coordinate is pivotal for the weighted majority when the $N$ other signs sum to $-2,0,2$. For each unit-weight sign the other unit-weight signs must sum to the opposite of $3X_0$. Overrides multiply each of these pivotal probabilities by $\alpha$, while each new coordinate correlates only on the two overrides. The program checks that the maximum is $m$ and sets $w=m^2+Nb^2+Z\,2^{2-2Z}$. This construction only supplies first coefficients. Neither the true function nor its spectrum is used as a negative example.

## 3. A separating inequality with spatial degree four

Let $g$ be any balanced sign, $L=g_1=\sum_i c_iX_i$, $e$ its even part, $y$ the even part of $T_a g$, $\mu_2=\|g_2\|_2^2$, $S_k=\sum_i c_i^k$, $r=a^2$ and $\sigma=1-r$. Here $0<a<1$. Define
$$
 V=\mathbb E\left[L^4\frac{y/r-r e}{\sigma}-6wL^2e\right].
$$
The first term pairs $L^4$ with $g_2$, since the multiplier is one in degree two and zero in degree four and $g_0=0$. The second uses $\langle L^2,e\rangle=\langle L^2,g_2\rangle$. The second Walsh projection of $L^4-6wL^2$ is
$$
 -8\sum_{i<j}c_ic_j(c_i^2+c_j^2)X_iX_j.
$$
Indeed the coefficient of $X_iX_j$ in $L^4$ is $c_i c_j[4(c_i^2+c_j^2)+12(w-c_i^2-c_j^2)]$. Therefore
$$
 \boxed{\quad V^2\le64\mu_2(S_4^2+wS_6-2S_8)
 \le128\mu_2 w m^2 S_4\le128\mu_2 w^2m^4.\quad}
$$
The first inequality is Cauchy–Schwarz, the other two use $S_6\le m^2 S_4$ and $S_4\le m^2w$. The middle upper bound is linearizable with $S_4=(3w^2-\mathbb E L^4)/2$. In particular at any fixed $t>0$ either sign gives the row
$$
 \pm 2V\le t\mu_2+\frac{128wm^2}{t}\,S_4 .
$$
These formulas apply without stationarity, monotonicity or a prescribed coefficient vector. The two files violate the middle bound by factors exceeding $27$ and $115$, respectively, and both violate even the last bound. The exact verifier also tests the full two-dimensional degree-two Gram inequality from Swap and the standalone degree-four one.

Independently the tenth moment of a sign sum with variance $w$ cannot exceed $945w^5$. Compare the coefficient of $t^{10}$ in $\prod_i\cosh(c_it)$ to that in $\exp(wt^2/2)$ using termwise domination. The first witness has tenth moment above $117.51$ against an upper bound below $100.02$. The second has tenth moment above $121.92$ against an upper bound below $99.42$.
