# A first-level criterion and order nine near three-bit majority

All signs are independent and uniform. Write $g=2f-1\in\{-1,1\}$. Reflect and reorder so that the first Walsh coefficients are $c_1\ge c_2\ge\cdots\ge0$, appending unused variables if needed. Put $w=\sum c_i^2$, $m=c_1$, $b=c_2$, $c=c_3$, $s=m+b+c$, $G=\operatorname{sgn}(X_1+X_2+X_3)$, $d=\Pr(g\ne G)$.

**First-level criterion.** The following statements hold without balance.

| $m$ | $w$ at least | conclusion | certificate |
|---|---:|---|---|
| $[.39,.62]$ | .700 | $s>1.36,\ d<.07$ | caps1, caps4 |
| $[.42,.55]$ | .692 | $s>1.36,\ d<.07$ | caps3 |
| $[.42,.55]$ | .690 | $s>1.34,\ d<.08$ | caps2 |

**Order nine.** For a balanced indicator $f$, let $a$ be the noise correlation, $p=(1-a)/2$, $q=1-p$. Write $\Delta_9=(p^9+q^9)/2-\mathbb E(T_a f)^9$. If $d$ is the distance to any three-bit signed majority, each of the following rows implies $\Delta_9>10^{-6}$. All endpoints are included.

| $a$ | $d$ at most | certified subdivisions |
|---|---:|---:|
| $[.25,.30]$ | .070 | 80 |
| $[.30,.37]$ | .075 | 103 |
| $[.37,.50]$ | .080 | 263 |
| $[.50,.60]$ | .085 | 181 |
| $[.60,.70]$ | .090 | 115 |
| $[.70,.95]$ | .100 | 98 |

Thus the first two first-level rows imply the comparison on $[.25,.95]$, the last on $[.37,.95]$. The two criteria can also be used separately. Neither asserts a bound outside its indicated ranges.

## 1. Initial exclusion for small $s$

Let $W$ denote the target lower bound on $w$. Decompose $g=u+X_1v$, where $u,v$ depend only on the remaining signs and $|u|+|v|=1$, $\mathbb Ev=m$. For $Z=\sum_{i>1} c_iX_i$,
$$
 \mathbb E[uZ]=\mathbb E Z^2=w-m^2,\quad
 c_2\le\min(m,1-m),\quad \Pr(u=0)\ge m.
$$
Suppose $s\le S$. In a window $l\le m\le h$, $Z$ has variance in $[W-h^2,1-l^2]$, with each coefficient at most $\min(h,1-l)$. The sum of its first $k$ coefficients is bounded by the integral of the top $1-l$ fraction of $|X_2+\cdots+X_{k+1}|$, since $\mathbb E|u|\le1-l$. The routine top takes the largest magnitudes first, allowing a partial last atom. For $k\ge2$, the sum is also at most $k(S-l)/2$ by ordering.

The additional estimate for caps4 is
$$
 .617\le m\le.62,\quad w\ge.70 \quad\Longrightarrow\quad
 \sum_{i=2}^6c_i<2.46-2m .
$$
To see this, take $H=\operatorname{sgn}(2X_1+X_2+\cdots+X_6)$. Conditioning on the five-sign sum gives first coefficients $.625,.25,.25,.25,.25,.25$, so $\mathbb E|2X_1+\cdots+X_6|=2.5$ where $X_1$ has weight two and the other five weights one. Write $e=\Pr(g\ne H)$ and $z=2.5-2m-\sum_{2\le i\le6}c_i$. The odd margin implies $z\ge2e\ge.625-m\ge.005$. The squared first-degree distance to $H$ equals
$$
 R=w-.546875-.25m+z/2\ge z/2-.001875.
$$
For a unit linear form $L$, $\mathbb E\exp(t|L|)\le 2\exp(t^2/2)$ by the product bound for cosh. Conditioning on the mismatch gives $\mathbb E[|L|\mid g\ne H]\le\sqrt{2\log(2/e)}$. Apply this to the normalized difference of first-level vectors to get $R\le8e^2\log(2/e)\le2z^2\log(4/z)$ when $z\le.04$. But $2z^2\log(4/z)-z/2+.001875$ is convex and negative on $[.005,.04]$, as the endpoint logarithms are below 7 and 5 respectively by the positive exponential series. This proves the extra estimate.

For each window use parameters $A>1,H_0\ge0$ and real $\lambda_f$ with a support
$$
 C+(A-1)x^2+\sum_f\lambda_f\cos(fx)\ge\max(H_0,Ax)\qquad (x\ge0).
$$
At $x=|Z|$ the right side is at least $A uZ+H_0\mathbf1_{u=0}$. Hence
$$
 w\le C+\sum_f\lambda_f\mathbb E\cos(fZ)+
 \max_{x\in\{l,h\}}(x^2-H_0x).
$$
Section 3 verifies that the right side is strictly below $W$ on all windows. This proves $s>S$.

## 2. Simultaneous control of the four tail slices

Let $J=0$ on three equal signs and $J=i$ when position $i$ is the sole minority. Each type has probability $1/4$. Set $B=\mathbf1_{g\ne G}$ and $p_j=\mathbb E[B\mid J=j]$. Exactly
$$
 c_i=.5-2d+p_i\quad(1\le i\le3),\qquad
 1.5-s=2d+p_0,\qquad p_i=1+c_i-s-p_0.
$$
The variables $-GX_i$ for $i>3$ are independent uniform signs independent of $J$. Let $V=w-m^2-b^2-c^2$. For $V>0$ define $Y=-G\sum_{i>3}c_iX_i/\sqrt V$, a unit-variance linear form in those signs. By ordering and $|c_i|\le2d$ for $i>3$, every coefficient of $Y$ has magnitude at most $\min(c,1.5-s)/\sqrt V$.

Put $r_j=\mathbb E[BY\mid J=j]$. From $\mathbb E[g\sum_{i>3} c_i X_i]=V$,
$$
 2\sqrt V=\sum_{j=0}^3r_j
 \le \sum_{j=0}^3 t_j p_j+\tfrac12\mathbb E\sum_{j=0}^3(|Y|-t_j)_+ .
$$
Here $0\le t_1\le t_2\le t_3\le t_0\le t_1+t_2+t_3$. This uses $BY\le Bt_j+(Y-t_j)_+$ and symmetry of $Y$ given $J$. Choose a support
$$
 C+Bx^2+\sum_f\lambda_f\cos(fx)\ge
 \tfrac12\sum_{j=0}^3(x-t_j)_+ \quad(x\ge0)
$$
where in this formula $B>0$ is a scalar. With an upper bound $K$ for $C+B+\sum\lambda_f\mathbb E\cos(fY)$, substitution of the $p_i$ and the sign of $t_0-t_1-t_2-t_3$ give
$$
 w\le m^2+b^2+c^2+\tfrac14\left[K+\sum_{i=1}^3t_i(1+c_i-s)\right]_+^2.
$$
This remains an upper bound if $V=0$. Section 3 certifies it is below $W$ on $S\le s\le T$, concluding $s>T$.

### Further joint constraints on degree three and the even part

These constraints are independent of the certificate. Use $V>0$, and now let $B$ again denote the mismatch indicator. Put $D_j=\Pr(g(X)=g(-X)\mid J=j)$ and $D=\sum D_j/4$, the full even Fourier mass. If $w_3$ denotes the degree-three mass, then
$$
 D_j\le 2\min(p_j,1-p_j),\qquad
 r_j^2+D_j/4\le p_j(1-p_j),\qquad
 w_3\ge(-.5+2d-p_0)^2+\sum_{j=0}^3(r_j-\sqrt V/2)^2.
$$
Indeed $B_*=(B(X)+B(-X))/2$ has mean $p_j$ and second moment $p_j-D_j/4$ conditionally, since it equals $1/2$ precisely on even pairs. Since $Y$ is invariant under the global flip and centered with unit variance on each type, the second inequality follows by Cauchy. For the third define the tail vector $h_j=\mathbb E[g X_{\rm tail}\mid J=j]$. The constant and the three products $X_iX_k$, $1\le i<k\le3$, are an orthonormal basis on the four types. Thus the degree-three mass using two head indices and one tail index equals $\frac14\sum_j\|h_j-\bar h\|^2$, with $\bar h=(c_i)_{i>3}$. Projecting onto $\bar h/\sqrt V$ gives components $2r_j-\sqrt V$. The head-only cubic coefficient follows directly from $G X_1X_2X_3=2\mathbf1_{J=0}-1$. In particular $D\le2d$ and $w_3\ge(.5-2d)^2$ for $d\le.25$.

## 3. First-level verifier

### Cosine products

For coefficients $0\le y_i\le b_*$ with $\ell\le\sum y_i^2\le h_*$, independence gives $P_f=\prod_i\cos(f y_i)$. Work at $f>0$. The bounding routine cap uses the following rules.

* When $f b_*<\pi/2$, $\cos(f b_*)^{h_*/b_*^2}\le P_f\le\exp(-f^2\ell/2)$. This follows by monotonicity of $\tan x/x$ on the first quadrant and integration of $-\tan x$.
* When $f b_*\ge 3\pi/2$ the interval $[-1,1]$ suffices. Otherwise count $k$ negative factors. A zero factor requires no estimate beyond including zero. For $k=0$ the exponential upper bound applies. For $k>0$ the negative factors form the largest $k$ coefficients and $k\le h_*(2f/\pi)^2$. Let $x$ bound their arithmetic mean from above, using $b_*,\sqrt{h_*/k}$ and any applicable sum bound from §1. Then
$$
 |P_f|\le
 \left[-\cos(\min(fx,\pi))\right]^k
 \exp\left[-\tfrac12 f^2(\ell-kx^2)_+\right].
$$
Indeed $\log(-\cos t)+t^2/2$ is concave for $\pi/2<t<3\pi/2$. Apply Jensen to the negative block at its actual mean $u$, using the ordinary Gaussian upper bound on the other block. When $\ell>kx^2$, keep the exponential penalty for $\ell-ku^2$ and use $u\le x$. When $\ell\le kx^2$, plain log concavity on the negative block suffices. For $fx\ge\pi$ the factor 1 safely bounds the cosine contribution. The sign is $(-1)^k$. In particular no lower bound $ku^2$ is substituted for an upper bound on that block's squared norm.

All tests substitute $3.1415926<\pi$ conservatively, verified for example by taking ten alternating terms in $16\arctan(1/5)-4\arctan(1/239)$ with the first omitted terms bounding the error. The degree-26 cosine Taylor polynomial is a lower bound, by repeated integration starting from $1-\cos x\ge0$. For powers in a lower bound, round the exponent up at 14 fractional binary digits and take repeated square roots and products rounded down. Upper bounds on $e^{-x}$ use $(1+x/2^{18})^{-2^{18}}$ with upward rounding. All fixed-point operations here have scale $10^{16}$.

### Continuous pointwise supports

The routine support constructs $C$ directly. Each branch on the right is a line. The four-hinge sum gives five lines by taking initial segments in order $1,2,3,0$. Subtract the positive quadratic and cosine sum from each line, bound the maximum on $[0,6]$ for §1 and on $[0,12]$ for §2 using step $1/128$, and increase by
$$
 \frac{2B+\sum|\lambda_f|f^2}{8\cdot128^2}
$$
for linear interpolation error, where $B$ denotes the actual positive quadratic coefficient. Beyond the last point check that the line minus quadratic is decreasing and bound the trigonometric contribution by $\sum|\lambda_f|$.

To get grid cosines, approximate the complex rotation at $x=f/128\le1/3$ with the first ten Taylor terms each for sine and cosine rounded down at scale $D_*=10^{16}$. Each component has error below $2/D_*$. Starting at $(1,0)$, rotate and round each component down after each multiplication. The Euclidean error after $j$ steps is at most $10j/D_*$ by induction, since the exact rotation is an isometry and the approximate vector has norm below 2. This allowance is included before computing $C$. Grid comparison uses a common denominator $2\cdot10^7 D_*\cdot128^2$.

### Parameter coverage

The beginning of each JSON file specifies $(m_{\min},m_{\max},S,T,W)$ at scale $10^4$. Successive initial windows end at the listed endpoints scaled by $10^5$. All support coefficients have scale $10^7$, frequencies scale 10. In §2 use
$$
 b=(1-j)(s-m)/2+j\min(m,1-m),\quad c=s-m-b,\quad 0\le j\le1.
$$
The box uses $s\in[S,T]$ and the indicated $m$ interval split at $1/2$. Split entries $-1,-2,-3$ bisect a box in $s,m,j$, respectively, and the stack handles the last child first. Entry $-4$ requires $\min s>3\max m$. A nonnegative entry selects a row with cap $\beta$ for the largest coefficient of $Y$ at scale $10^3$. When $\beta<1$ use one common choice $N=c$ or $N=1.5-s$ and verify
$$
 N^2+\beta^2(m^2+b^2+c^2)\le \beta^2 W
$$
at all eight corners. This test and the final bound of §2 are convex in $(m,b,c)$, which are separately affine in $(s,m,j)$, so corner tests suffice. The stack must be empty at the end. Rounded upward maxima of the two exclusion bounds are listed in first.log.

## 4. The ordered-slice perturbation argument

Write $M=(1+G)/2$. For core observations $x\in\{-1,1\}^3$ put $K_{xy}=p^{d_H(x,y)}q^{3-d_H(x,y)}$ and $A_x=\sum_{M(y)=1}K_{xy}$. Let $u,v$ be the posterior probabilities of additions and deletions. At each $x$, $0\le v\le A=A_x$ and $T_a f=A+u-v$. Monotonicity of the power derivative gives
$$
 (A+u-v)^9-A^9
 \le (A+u)^9-A^9-\big[A^9-(A-v)^9\big].
$$
Let $t_y$ be the mismatch probability on true slice $y$. In each group, $M(y)=0$ for additions or $M(y)=1$ for deletions, the $t_y$ sum to $\tau=4d$ by balance.

### Ordered moment majorant

Fix one of the two groups. Let $I_y$ be the tail indicator of its modifications on slice $y$, and arrange the four indices $y_i$ so $t_{y_i}$ is decreasing. Set $t_{y_5}=0$ as a convention. For integer $j\ge1$, $r=a^2$, $P=1+(j-1)r$, the ordinary cube hypercontractive inequality gives
$$
 \mathbb E\big(T_a^{\rm tail}\sum_i K_{xy_i} I_{y_i}\big)^j
 \le
 \left[\sum_{i=1}^4(t_{y_i}-t_{y_{i+1}})
       \left(\sum_{k\le i} K_{xy_k}\right)^P\right]^{j/P}.
$$
To justify the right side, charge to index $i$ the increase of the $P$-th power when its contribution is appended. Its increment is zero unless $I_{y_i}=1$, and is then bounded by the increment with all previous terms present by convexity. Take expectations and telescope. This controls arbitrary dependence across slices. The displayed majorant is convex in the ordered list since $j/P\ge1$. The first moment is exact.

At fixed $\tau>0$ an ordered list lies in the convex hull of lists constant $\tau/n$ on an initial segment of size $n$ and zero elsewhere. Its weights are $n(t_{y_n}-t_{y_{n+1}})/\tau$. Consequently a convex upper bound on the total gain can be maximized over these vertices after summing over all observations. Allowing all orderings gives all nonempty subsets of the corresponding group.

### Loss via a supporting line

Put $F(z)=\sum_{i=0}^8(1-z)^i$, convex and decreasing on $[0,1]$. Select any $\theta_x\in[0,1]$ independent of the lists, set $U=-F'(\theta_x)\ge0$ and $R=F(\theta_x)+\theta_x U$. Then
$$
 \mathbb E[A^9-(A-v)^9]=A^8\mathbb E[v F(v/A)]
 \ge A^8R\mathbb Ev-A^7U\mathbb Ev^2.
$$
The negative of this lower bound, with the ordered upper bound on $\mathbb Ev^2$, is convex as required. Thus for $t=4d_{\max}$, write $K_S(x)=\sum_{y\in S} K_{xy}$ and $e_j=j/(1+(j-1)r)$. For nonempty addition and deletion subsets $S$ and $Q$, respectively, with $n=|S|$, $k=|Q|$, put
$$
 H_S=\sum_x\sum_{j=1}^9 {9\choose j} A^{9-j} K_S(x)^j(t/n)^{e_j},
$$
$$
 L_Q=\sum_x \left[A^8R K_Q(x)t/k
          -A^7U K_Q(x)^2(t/k)^{e_2}\right].
$$
For fixed tangents each vertex upper bound on gain divided by $\tau$ is nondecreasing with $\tau$, because $e_j\ge1$ and the only negative term is linear. Including the zero-modification case yields
$$
 8\Delta_9(f)\ge 8\Delta_9(M)
      -\max(0,\max_S H_S-\min_Q L_Q).
$$

### Noise intervals and rounding

The program ordered.py uses scale $10^{12}$ and an adaptive bisection of the six intervals. The dictator and majority ninth moments are increasing in $a$ by the noise semigroup and Jensen. Bound their difference by the left dictator minus the right majority. In order of increasing number of positive signs, the four possible $A_x$ are $3p^2-2p^3,2p-3p^2+2p^3$ and their complements in reverse order. These are monotone by differentiation. Positive powers of the kernel are bounded by enclosing each $p,q$ separately. For bases in $[0,1]$ take the upper base and the exponent at the right endpoint, rounded down to 24 fractional binary digits, with upward integer square roots and products. The loss uses lower bounds in its positive term and upper bounds in the subtracted term. The tangents are clamped to the unit interval, so no accuracy of the heuristic choice is assumed. They are invariant under permutations of the three coordinates. It suffices to test seven subsets up to these permutations in each group, classified by inclusion of the extreme core and the number of boundary cores. The masks in the code correspond to weights $0,1,1,1$ for the addition group, with bitwise complements for the deletion group. The final lower bounds appear in ordered.log.

## Reproduction

In this directory, with Python 3.10 or later and assertions enabled, run

~~~text
python -B first.py
python -B ordered.py
~~~

The only required input files besides these programs are caps1.json through caps4.json. No search package or floating-point optimization is needed to verify the statements. Search scripts are separate from verification.
