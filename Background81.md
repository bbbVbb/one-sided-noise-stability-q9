# One-sided noise stability of balanced Boolean functions through order 81/10

**Proof notes · 15 December 2026**

We prove a quantitative one-sided moment comparison on every finite uniform sign cube for every real exponent from 2 to 8.1. We first establish ninth-moment estimates near the two noise endpoints and for functions with a large first Fourier coefficient. For the remaining functions we minimize one rational polynomial surrogate throughout the middle noise interval. This permits use of a derivative equality without estimating the error in its derivative. A finite set of certificates controls both the continuous spatial variables and all Walsh degrees. The general ninth-moment problem remains open in this work.

## 1. Statement

Let $n\ge1$, let $X$ be uniform on $\{-1,1\}^n$, and let $f$ be an indicator with mean $1/2$. Given $X$, flip the coordinates independently with probability $p=(1-a)/2$ to obtain $Y$, and put $q=1-p$. Write $T_a f(X)=\mathbb E[f(Y)\mid X]$. Take $0\le a\le1$. Negative correlations give the same moments by reflection of all inputs. Set
$$
g=2f-1,\quad h=T_a g,\quad U=T_a f,\quad r=a^2,\quad s=1-r.
$$
Let $g_d$ denote the projection on Walsh degree $d$, $w_d=\mathbb E g_d^2$, $c_i=\mathbb E[gX_i]$, and
$$
L=g_1=\sum_i c_iX_i,\quad w=w_1,\quad m=\max_i|c_i|,\quad
\delta=(1-m)/2,\quad S=r-\mathbb E h^2 .
$$
Thus $\delta$ is the minimum disagreement probability with an indicator of a signed coordinate. Our sign convention for the moment gap is
$$
\Delta_b(f,a)=\frac{p^b+q^b}{2}-\mathbb E U^b.
$$

**Theorem 1.** For $2\le b\le81/10$,
$$
 \Delta_b(f,a)\ge\delta rs/400000.
$$
For $0<a<1$ equality in the unstrengthened comparison holds precisely for signed coordinate indicators. At $a=0,1$ all balanced indicators give equality. The unstrengthened comparison holds for balanced functions with range in $[0,1]$ as well.

**Theorem 2.** For $2\le b\le9$ the same bound and equality characterization for indicators hold if any one of the following conditions holds:
$$
 m\ge.55,\quad w\ge.704,\quad a\le.335,\quad a\ge.945 .
$$
The accompanying ninth-moment supplement gives further ranges. Throughout this paper decimal endpoints denote rationals. The assertions apply to the entire stated parameter sets, with no restriction to monotone functions. The proof uses exact computation. This manuscript and its technical appendices have undergone internal checks only.

In the symmetric moment comparison the two label contributions are added. A loss for one label can then pay for a gain for the other. The symmetric results [1,2] therefore leave a separate one-sided question. The proof here uses neither symmetric endpoint as an input. We use the two-contact interpolation argument of [3] in a quantitative form.

## 2. A single surrogate for the whole middle interval

For an ordinary polynomial $P$ write
$$
 D_P(a)=F_P(a)-\tfrac12\mathbb E P(h),\qquad
 F_P(a)=\tfrac14[P(a)+P(-a)] .
$$
We use $P_9(h)=(1+h)^9$, so $D_{P_9}=256\Delta_9$, abbreviated $D_9$. For $\beta=81/10$ put $P(h)=10^{-10}\sum_{i=0}^9 c_i^* h^i$ with the following ascending coefficients.

| $i$ | $c_i^*$ | $i$ | $c_i^*$ |
|:---|---:|:---|---:|
|0|9330303136|5|570354036133|
|1|75575677392|6|294711339506|
|2|268294974330|7|88399054368|
|3|545530141228|8|12122802261|
|4|695540609133|9|141085245|

**Uniform approximation.** On $[-1,1]$ the absolute error from $256((1+h)/2)^\beta$ is at most $\epsilon=.0000034$. Indeed, set $h=2x^{10}-1$ for $0\le x\le1$. After multiplying by $10^{10}$ the difference becomes an integer polynomial of degree 90, with coefficient of $x^{10k}$ equal to $2^k\sum_{i\ge k}(-1)^{i-k}\binom ik c_i^*$ and coefficient $-256\cdot10^{10}$ at $x^{81}$. For coefficients $v_j$ the degree-90 Bernstein controls are $\sum_{j\le i}v_j\binom ij/\binom{90}j$. Subdividing at midpoints gives all controls between $-34000$ and $34000$ in six leaves. See `dual/power/Power.py`. Equality occurs at $x=0$. Consequently
$$
 |D_P-128\Delta_\beta|\le\epsilon .
$$

**Minimization rule.** Fix the whole truth table of the function, so $m,w$ are constant in $a$. If the true normalized gap is at least $b_0$ at both ends of an interval, and $D_P\ge\eta$ at all its interior stationary points, the true gap throughout is at least
$$
 \min\{b_0-2\epsilon,\eta-\epsilon\}.
$$
Take a minimum of the polynomial $D_P$ on the closed interval, then transfer the value back. No derivative approximation occurs. A table restricted to stationary points cannot by itself settle an arbitrary noise value.

## 3. Boundary estimates and the ninth moment

The following computations are expanded in the named technical appendices, included with their integer tables and checkers. Section 8 specifies their use in the proof. We first record the range and the normalization of each input.

**Near a coordinate.** For $m\ge.70$ and also for $m\ge.60$ with $a\le.28$, the estimate is $\Delta_9\ge\delta rs/102400$. For the latter range one also has $D_9(.28)\ge.0036\delta$. See `near9/Near9.md`. The two input slices in the nearest signed coordinate are written as $k$ and $1-l$. Both error sets have mass $\delta$. Their noisy values $K,H$ give full posteriors $qK+p(1-H)$ and $pK+q(1-H)$. This representation allows overlap of the two error sets.

For $.60\le m\le.70$ take the minimum of $D_9$ on $[.28,.93]$. At the right endpoint and above, `rev9/High.md` gives $\Delta_9\ge\delta(1-a)/500$. In the rectangle $\delta\in[.15,.18]$, $a\in[.28,.32]$, `rev9/Patch.md` gives $\Delta_9\ge\delta(1-a)/51200$. At every remaining interior minimum the two-slice certificate `nearjoint/NearJoint.md` gives $D_9\ge.001$. It uses the small-set projection bound of `rev9/Level.md` and 74 parameter boxes. Thus $D_9\ge.0034\delta$ throughout this middle interval, using $\delta\le.20$. Combining all ranges gives the displayed bound with denominator 102400 for every $m\ge.60$.

**Correlation endpoints.** Suppose now that $m\le.60$. We have $w\le.75$ by the cosine argument in Section 1 of `high/HighNine.md`. The endpoint inputs are

| $a$ | bound on $D_9$ | source |
|:---|:---|:---|
| $[0,.28]$ | $.01 r$ | `low/LowNine.md` |
| $[.99,1]$ | $.05 s$ | `high/HighNine.md` |
| $[.28,.425]$ | $.0001$ if $D_9'\ge0$ | `outskirts/LowBand.md` |
| $[.945,.99]$ | $.0001$ if $D_9'\ge0$ | 32 upper tables |

The last two lines follow from positive derivative multipliers as in Section 4.

The direct anchor at $a=.335$ satisfies $\Delta_9\ge10^{-6}$. Four tables have zero derivative multiplier and give $D_9\ge.001$ where applicable. The other cases follow from two first-level facts. First, $m\le.42$ implies $w\le45/64$ by `prior/audit6/small/Maj5.md`. Second, $.39\le m\le.62$ and $w\ge.70$ imply distance less than $.07$ from a signed three-coordinate majority. Up to distance $.07$ the ninth-moment gap exceeds $10^{-6}$ for $.25\le a\le.95$. See `major/Major.md` and the explicit partition in `outskirts/DirectAnchor.md`. In particular this also covers $w\ge.704$ and $m\le.60$ throughout $[.335,.945]$, and the same interval when $m\in[.50,.60]$ and $w\ge.700$.

Minimize $D_9$ separately on $[.28,.335]$ and $[.945,.99]$. In each interval the right endpoint has the stated direct anchor or high-end estimate. At an interior minimum the derivative vanishes, and at a left-end minimum it is nonnegative. Thus $D_9\ge.0001$ on both intervals. This use of the left endpoint is essential at $.945$.

**A wider range of first coefficients.** For $.55\le m\le.60$, minimize $D_9$ on $[.335,.945]$. Both endpoints have just been bounded. At an interior minimum up to $.425$ use the low tables. Between $.42$ and $.85$ the shared projection of the two error sets gives $D_9\ge.001$ at stationary points by `nearjoint/Projection55.md`. In detail, $L_0=(k-l)_1$ has squared norm $w-m^2\le.4475$. The degree-three projection of $L_0^3$ has squared norm at most $6(.4475)^2(w-m^2)$. Completing a square against the cubic projection of $k-l$ tightens the slice estimate. This is checked on 49 closed parameter boxes. Finally the direct estimate of `rev9/Band.md` gives $D_9\ge.001$ for $.50\le m\le.70$ and $.80\le a\le.945$. These intervals overlap. The minimum is at least $.0001$.

## 4. A joint spatial and spectral test

Write $D_i h(x)=(h(x)-h(x^{\oplus i}))/2$ where the superscript denotes a flip. Let
$$
\mathcal L=\sum_iD_i,\quad j=s(\mathcal L-1)h,\quad
G=\sum_i(D_i h)^2,\quad b_x=\sqrt{sG/r},\quad H=1-h^2-b_x^2.
$$
Here $b_x$ is a gradient variable, distinct from a moment exponent. The number operator $\mathcal L$ is self-adjoint and equals $d$ on degree $d$. At the antipodal pair $x,-x$ write
$$
(g,g^-)=(e+o,e-o),\quad (h,h^-)=(u,v)=(y+z,y-z),\quad
(j,j^-)=(j_E+j_O,j_E-j_O).
$$
Choose the representative so $e\in\{-1,0,1\}$ and $o=1-e^2$. In particular $u,v\in[-1,1]$ can be arbitrary in the relaxed test. The values of the linear projection are $L,-L$. Brackets denote the mean of both evaluations, with the corresponding values of all variables. Each expression is invariant upon reversing the representative with all odd quantities negated.

On a closed parameter box let $l\le w\le W$ and $m_-\le m\le M$. Put $K=a\sqrt{W/s}$. For the row functions $X_i$ (distinct from the input coordinates) we need, at stationarity,
$$
\mathbb E X_i\le\sum_{k\ge0}w_{k+1}Y_i(k).
$$
The weights sum to one by balance and Parseval. The rows numbered 0–19, 32–34 are equalities under the stationary hypothesis. The remaining active rows require nonnegative multipliers.

Let $R$ be $P$ or $P_9$ and put $d=8$ or $9$, respectively. Here $d$ is a divisor used in the derivative row. The surrogate itself has degree nine. Use
$$
 X_{32}=\langle R'(h)(sh+j)/d\rangle,\quad
 Y_{32}=as[R'(a)-R'(-a)]/(2d).
$$
By the Walsh expansion $a\partial_a h=\mathcal L h$, and hence
$$
 Y_{32}-\mathbb E X_{32}=(2as/d)D_R'(a).
$$
Let the multiplier of each inequality be nonnegative. Equality rows can have either sign. Define
$$
 A=F_R(a)-[R(u)+R(v)]/4+7y+\sum_i\lambda_i X_i,\quad Z_k=\sum_i\lambda_i Y_i(k).
$$
The term $7y$ has mean zero. The spatial test gives $A\ge T+\eta$ and the spectral test $Z_k\le T$ for every $k\ge0$. Averaging and using $\sum w_{k+1}=1$ gives
$$
 D_R(a)-\lambda_{32}(2as/d)D_R'(a)\ge\eta.
$$
In particular this controls all stationary points, as well as a left-end minimum for positive $\lambda_{32}$. Neither use requires the multipliers to be differentiable across boxes. A negative $T$ is allowed. The remaining rows are given explicitly below for reproducibility.

## 5. Rows for one antipodal pair

Write $I=\mathbf1_{k=0}$, $E=\mathbf1_{k\ \mathrm{odd}}$, $O=1-E$, $t=a^{k+1}$ and $J=skt$. In the following arrays the entries of each list correspond in order. Zero multipliers at indices 22, 23, 26, 27, 28 and 31 are mandatory. Some row numbers have different meanings in earlier certificates.

**Linear and quadratic rows.** Use
$$
\begin{aligned}
 X_{0:3}&=(1,y,e,j_E), &Y_{0:3}&=(1,0,0,0),\\
 X_{4:8}&=(y^2,z^2,ey,oz,e^2),&Y_{4:8}&=(Et^2,Ot^2,Et,Ot,E),\\
 X_{9:12}&=(yj_E,zj_O,ej_E,oj_O),&Y_{9:12}&=(EtJ,OtJ,EJ,OJ),\\
 X_{20:21}&=(j_E^2,j_O^2),&Y_{20:21}&=(EJ^2,OJ^2).
\end{aligned}
$$
These identities use the degree multipliers $t,J$ of $h,j$ and the parity of $k+1$. In particular $E$ selects the *even* degrees. The next rows are
$$
\begin{aligned}
X_{13}&=\langle H\rangle,&Y_{13}&=1-t^2-s(k+1)a^{2k},\\
X_{14}&=\langle 2rhH+(1+r)h^3+jh^2\rangle,&Y_{14}&=0,\\
X_{15:19}&=(L^2,Lo,Lz,Lj_O,L^2(y-re)),&Y_{15:19}&=(I,I,aI,0,0),\\
X_{25}&=X_{29}=0,&(Y_{25},Y_{29})&=(W-I,I-l).
\end{aligned}
$$
Indeed $\mathbb E G=\sum_d d a^{2d}w_d$, $L^2$ has degrees zero and two, and $h-rg$ has no degree-two component. For row 14 and a later row use
$$
2\mathbb E hG=\mathbb E h^2\mathcal L h,\qquad
3\mathbb E h^2G=\mathbb E h^3\mathcal L h+2\sum_i\mathbb E(D_i h)^4 .
$$
Both follow by writing $h=A+X_iB$ and averaging in $X_i$ before summation. The first proves row 14 by expansion and $\mathbb E h=0$.

**A bound on the even part.** Use
$$
X_{30}=e^2L^2,\qquad Y_{30}=.75-I-.43 E+(M-.5)_+\exp[-4.9(l-M^2)] .
$$
For a real number $v$ we have
$$
2ov-v^2+\cos(\pi v)/\pi+e^2(.43+v^2)\le .75.
$$
If $o=0$, use $.43+1/\pi<.75$. Otherwise $z_0=v-o$ reduces this to $z_0^2+\cos(\pi z_0)/\pi\ge1/4$. The function is even and has its minimum on the positive half-line at $1/2$, by the sine chord on $[0,\pi/2]$ and $|\sin|\le1$. Average at $v=L$. The cosine average is $\prod_i\cos(\pi c_i)$. It is nonnegative for $m\le1/2$. For $m>1/2$ every other coefficient has magnitude at most $1-m$, by testing $g$ against the sum of two appropriately signed coordinates. Bound the exceptional cosine in magnitude by $\pi(m-.5)$ and the rest by $\exp(-\pi^2 c_i^2/2)$. This yields the displayed row.

**Two gradient weights.** Let $B_1=\sum_i c_i X_iD_i h$. Then $\mathbb E B_1=aw$ and $B_1\le\sqrt{wG}\le K b_x$. The commutator of $\mathcal L$ and multiplication by $L$ is
$$
\mathcal L(Lh)-L\mathcal L h=Lh-2B_1.
$$
Take the inner product with $h$ and use self-adjointness. This gives $\mathbb E h B_1=\mathbb E[L h^2]/2=\mathbb E[Lyz]$. Taking the inner product with $h^-$ instead, the term $Lhh^-$ has zero average and
$$
s\,\mathbb E[h^- B_1]=\mathbb E[L(yj_O-zj_E)].
$$
Multiplication by the nonnegative weights $1+h$ and $1+h^-$ proves
$$
\begin{aligned}
X_{24}&=Lyz-K\langle(1+h)b_x\rangle,& Y_{24}&=-aI,\\
X_{36}&=L(yj_O-zj_E)-Ks\langle(1+h^-)b_x\rangle,&Y_{36}&=-asI .
\end{aligned}
$$
Row 36 uses the gradient at one input and the posterior at the opposite input. Thus it restricts pairs whose separate pointwise bounds may look feasible.

**Edge tests.** Every cut $c$ in the table contributes one row starting at 40. With $\nu=1$ if $c\ge0$ and $-1$ otherwise, set
$$
\phi_c(v)=\frac{\nu(\nu(v-c))_+^2}{(1-|c|)^2},\qquad
X=\langle(sh+j)\phi_c(h)-r b_x^2\phi'_c(h)\rangle,\qquad Y=0 .
$$
The derivative is convex. On each edge the secant slope is bounded by the mean of the derivatives at its two ends. Multiplying by the squared half-difference and summing gives $\mathbb E\phi_c(h)\mathcal L h\le\mathbb E\phi_c'(h)G$. This proves the row since $sh+j=s\mathcal L h$.

## 6. Joint tests through degree four

Write $S_i=\sum_j c_j^i$ for even $i$, $Q=(l+W)/2$ and $V=3l-2M^2$. The added identities
$$
X_{33}=L^2(j_E-sy),\qquad X_{34}=L^3(z-a^3o-asL),\qquad Y_{33}=Y_{34}=0
$$
use the degrees $\{0,2\}$ of $L^2$ and $\{1,3\}$ of $L^3$. The constant and degree-two coefficients of $j-sh$ vanish. At degrees one and three the coefficients of $h-a^3g-asL$ vanish. Orthogonality proves both assertions.

The fourth moment identity $\mathbb E L^4=3w^2-2S_4$ gives
$$
X_{35}=L^4,\qquad Y_{35}=3(l+W)I-3lW-2m_-^4
$$
by a secant bound and $S_4\ge m_-^4$. Define
$$
R_4=\langle3rh^2H-3rh^2+(1+2r)h^4+jh^3\rangle .
$$
The second edge identity of Section 5 gives $\mathbb E R_4=-2s\sum_i\mathbb E(D_i h)^4\le -2sr^2S_4$, using $\mathbb E[x_iD_i h(x)]=ac_i$. Subtracting $sr^2 L^4$ cancels the unknown $S_4$ in the expectation bound. The tangent inequality $w^2\ge Q(2w-Q)$ now proves
$$
 X_{37}=R_4-sr^2L^4,\qquad Y_{37}=-3sr^2Q(2I-Q).
$$

Finally the degree-three projection $P_3=(L^3)_3$ satisfies
$$
\begin{aligned}
\mathbb E(L^4-oL^3)&=-\mathbb E[g_3P_3],\\
\mathbb E P_3^2&=6(w^3-3wS_4+2S_6)
 \le 6w^3-9Vw^2+3V\mathbb E L^4 .
\end{aligned}
$$
Indeed $P_3$ has coefficients $6c_ic_jc_k$ on the distinct triples. Use $S_6\le M^2S_4$ and $3w-2M^2\ge V$. Bounding $-2\tau\mathbb E[g_3P_3]$ by $w_3+\tau^2\mathbb E P_3^2$ proves rows 38 and 39, with $\tau=1/5,2/5$ respectively as follows.
$$
\begin{aligned}
X&=(2\tau-3\tau^2 V)L^4-2\tau oL^3,\\
Y&=\mathbf1_{k=2}+\tau^2\left(Q^2(6Q-9V)+18Q(Q-V)(I-Q)
 +(18W-9V)_+ (W-l)^2/4\right).
\end{aligned}
$$
The last term bounds the error in replacing $6w^3-9Vw^2$ by its tangent at $Q$, since half its second derivative is $18w-9V$. The same argument applies even if this derivative changes sign inside the box.

## 7. Spatial domain and rational certification

**Conditional first-level bounds.** The spatial test treats $L,j_E,j_O$ as unrestricted real numbers. At either input let $t_0=|h|$ and use $x=1-t_0$ as a local scalar, keeping $b_x$ as the gradient magnitude at that input. The allowed gradient satisfies $0\le b_x^2\le C$ for each of
$$
\begin{aligned}
 C_0&=1-t_0^2,\\
 C_1&=1-t_0^2-\frac{1-a}{1+a}(1+t_0)(a-t_0),\\
 C_2&=\frac{4a}{s\log((1+a)/(1-a))}\,x^2\log(2/x),\\
 C_3&=1-t_0^2-\frac{a+3/4}{1-a}(1-t_0)(t_0-a)\qquad(a\ge .4).
\end{aligned}
$$
The entropy expression at $x=0$ has value zero. Given the noisy input, the standardized coordinate residuals of the other cube point are orthonormal. Their projection energy for the Boolean output equals $b_x^2$, giving $C_0$. The proof of $C_1$ is in `prior/Seventh/biased_cap.md`, of $C_2$ in the entropy calculation of `prior/Seventh/joint7_newrows.md`, and of $C_3$ in `prior/lead/Cap.md` with `Cap.py`. Each bound applies for all $t_0$ in its stated parameter range. Where a correction has the wrong sign it follows from $C_0$.

The tests use separate upper chords in $a$ for these bounds. For $C_1,C_3$ convexity follows by two differentiations. For $C_2$ put $z=\operatorname{atanh}(a)$. Its scalar coefficient equals
$$
 \frac{2}{\sqrt{1-a^2}}\int_0^1\cosh(uz)\,du .
$$
The factors are nonnegative, increasing and convex on the positive half-interval. On a spatial interval the logarithmic term has the polynomial upper bound $x^2\log(2/x)\le x x_0+x^2(\log(2/x_0)-1)$ for an interior $x_0>0$. The logarithms in the tests use the odd series in $(v-1)/(v+1)$ after scaling $v$ by powers of two, with a geometric bound on the tail. Square roots are bounded by scaled integer square roots with outward rounding.

**Certification.** The spatial implementation retains degree eight in $a$ since the two odd top terms of $F_R$ cancel. The univariate controls in $u,v$ have degree nine. Split at zero and at every active cut. Bound the terms involving the gradient by nonnegative multiples of the individual upper caps, using the endpoint chord for a dependence on the opposite posterior. The remaining expression is a polynomial in each subrectangle. For each Bernstein control, complete the two squares in $j_E,j_O$. The only remaining test is nonnegativity of a quartic on the entire real $L$ axis. The checks use directed integer rounding with a reserve for the linear terms in $j_E,j_O$, as detailed in `center/Spatial.md`. The surrogate implementation `lead/PolySpace.py` changes the benchmark, the two single-site powers and the derivative coefficients, clearing the additional denominators before integer arithmetic.

The alternate pass replaces the quartic test by a Gram matrix test and replaces both the monomial and parameter controls. It shares the spatial reduction and gradient code with the first pass. Neither pass needs the floating-point search.

## 8. All degrees and the finite proof archive

The endpoints for $a,m,w$ are in units of $10^{-4}$, the cuts in units of $10^{-3}$ and the multipliers in units of $10^{-9}$. Within one box the two multiplier vectors interpolate linearly in $a$. The tests check all multiplier signs at both ends. The bounds on $m,w$ need no interpolation.

On the unit local correlation interval the spectral expression has the form
$$
 C+(A_0+kA_1)a^{k+1}+(B_0+kB_1+k^2B_2)a^{2k}.
$$
Here $C$ distinguishes the special levels $k=0,2$ and the two remaining parities, while the other coefficients depend only on parity. All coefficients are polynomials in the local parameter once the positive exponential correction in row 30 is bounded above. When the extra exponential term in row 30 is active, the tables have $l\ge M^2$. An even Taylor partial sum bounds the exponential from above. The parity-dependent terms follow immediately from the row list. For example $B_2=rs^2\lambda_{21-E}$.

For $a\le h_0<1$, choose $N\ge4$ with $h_0(N+1)\le N$. The terms $k^i h_0^{jk}$ are nonincreasing for $k\ge N$ and $0\le i\le j\le2$, $j=1,2$. Thus one can add to the two bounds on $C$ the error
$$
(\|A_0\|_1+N\|A_1\|_1)h_0^{N+1}
 +(\|B_0\|_1+N\|B_1\|_1+N^2\|B_2\|_1)h_0^{2N}
$$
using coefficient one-norms. This controls the infinite tail. For the finite levels the arithmetic controls the entire closed interval in $a$. The second implementation has a separate interval estimate for the spectral tail. See `spectrum/Spectrum.md` and `spectrum/Power.md` for the two passes. When $k=2$ the row distinguishing the third Walsh degree is included explicitly.

The 182 tables cover $.335\le a\le.945$ on each of the following two closed rectangles in the other parameters:
$$
 [0,.50]\times[0,.704],\qquad [.50,.60]\times[0,.70].
$$
At $m=.50$ one can use the first rectangle. A separate partition check uses all endpoints, giving 798 closed cells. It assigns 57 cells with $m\ge.50,w\ge.700$ to the majority bound of Section 3. The other 741 are covered by tables. The sign of the derivative is immaterial at an interior minimum. The tested allowance is $1/5000$ in the first pass and $1/10000$ in the alternate pass.

To reproduce the computations, unpack the proof archive and run `python -B check.py all 4` in its root with Python 3.12, NumPy and assertions enabled. The number of processes is adjustable. The stages are as follows.

| Stage | Inputs | Check |
|:---|:---|:---|
| base | Endpoint and slice estimates, projection and majority bounds | 16 script invocations including the direct .335 anchor |
| ends | Eight lower and 32 upper tables | Spectral and spatial bounds, positive derivative signs and coverage |
| A | The 182 polynomial tables | Exact polynomial identity and bound, all degrees and all real spatial values |
| B | Same bytes | Alternate spectral test, Gram test and Bernstein controls |

The analytic reductions in the appendices are part of the proof. Passing the scripts alone does not check these reductions. The verifier rejects a missing coverage cell, a mismatched polynomial or an unresolved inequality. A separate file manifest identifies the version tested. No step assumes a conjectural ninth-order comparison in the uncovered region.

## 9. Completion and interpolation

For $0<a<1$, Parseval gives
$$
 rs(1-w)\le S\le r(1-w)\le4r\delta,\qquad S\ge\delta rs/2 .
$$
For the last bound, when $m\le.72$ use $w\le.75$. Otherwise write $g=A+X_1 B$ with $\mathbb E B=m$ after a reflection. Then $w\le m^2+\mathbb E A^2\le m^2+1-m$, since $A^2=1-|B|$. Thus $\Delta_2=S/4$ is at least $\delta rs/8$.

**Interpolation.** If $V$ is equiprobable on $p,q$ and $U$ has its mean, put $D_z=\mathbb E V^z-\mathbb E U^z$. For $2<z<b$ and $0<p<q<1$, match the values and first derivatives of $t^z$ at both nodes by $P_0(t)=A+Ct+Bt^2+Dt^b$. Uniqueness and existence follow because a nonzero homogeneous solution with two double zeros would require two distinct zeros of its second derivative, affine in $t^{b-2}$. If that derivative vanishes identically the affine solution must also vanish.

By Rolle's theorem $R_0=P_0-t^z$ has a second derivative with two zeros between the nodes. As a function of $t^{b-2}$ that derivative is affine minus a strictly concave positive power times a positive constant. The secant of that power through the two roots has strictly positive intercept and slope. Thus $B,D>0$, and $R_0''$ has successive signs $+,-,+$. It follows that $R_0\ge0$ outside the nodes by convexity and also between them, since an additional zero would force a third zero of the second derivative. Now $A\ge0$ and convexity on $[0,p]$ gives $A+pC\le0$. Hence $A+C\le0$, so $P_0(1)\ge1$ implies $B+D\ge1$. If both endpoint gaps are nonnegative this proves
$$
 D_z\ge B D_2+D D_b\ge\min(D_2,D_b).
$$
Apply this first with $b=9$ in Section 3. On each of the stated ranges $D_9\ge.0001$ implies
$$
 \Delta_9\ge1/2560000\ge\delta rs/320000,
$$
since $\delta rs\le1/8$. The estimates $.01r$ and $.05s$ near the endpoints and the near-coordinate estimate also imply $\Delta_9\ge\delta rs/400000$. This proves Theorem 2 and treats these cases for Theorem 1.

Fix any remaining function, so in particular $m<.55$. If $m\ge.50$ and $w\ge.70$ the majority bound covers the middle interval, so this case too is finished. The remaining functions are in the two table rectangles. For either boundary $a=.335,.945$, we have $D_9\ge.0001$ and $S\ge rs/4$ by $w\le.75$. Hence $128\Delta_2\ge8rs>.00005$. Interpolation gives $128\Delta_\beta\ge.00005$ there. For the same fixed function, at every interior minimum of $D_P$ on this interval we have $D_P\ge.0001$ by Sections 4–8. Section 2 now gives
$$
 128\Delta_\beta\ge\min\{.00005-2\epsilon,.0001-\epsilon\}
 =.0000432>1/25000.
$$
Thus $\Delta_\beta>1/3200000\ge\delta rs/400000$. Interpolating once more, this time with $b=\beta$, proves Theorem 1. If $0<a<1$ the lower bound is positive unless $\delta=0$. Direct substitution proves the converse and settles $a=0,1$.

For Theorem 1, a balanced function into $[0,1]$ is a convex combination of balanced indicators. Indeed a fractional vertex of this slice of the box would have at most one fractional coordinate, impossible because its coordinate sum is an integer. For $a>0$ the noise operator is invertible on the finite cube. Strict convexity of $t^b$ then gives strict inequality for every nontrivial mixture of distinct indicators. At $a=0$ all these functions give equality.

## 10. Limitations and references

The global conclusion proved here is for powers through $81/10$. Theorem 2 gives genuine ninth-moment comparisons in the indicated regions. Additional stationary certificates in the supplement have only their stated force. A negative value in a relaxation is not the truth table of a Boolean function. An earlier three-bit majority calculation bounds the right endpoint of the universal interval beginning at two strictly below $9.861349946653405$. That upper bound is independent of this proof. It does not decide the ninth moment.

[1] A. Javanmard, V. Mirrokni and D. P. Woodruff. *A proof of the symmetric q-stability conjecture for Boolean functions on [1/2,9].* [arXiv:2612.11578](https://arxiv.org/abs/2612.11578).

[2] J. Chen, S. Watanabe and L. Yu. *Symmetric noise stability on the hypercube, order 1/2.* [arXiv:2612.13118](https://arxiv.org/abs/2612.13118).

[3] L. Yu. *Noise stability on the hypercube, order 7/8.* [arXiv:2611.00868](https://arxiv.org/abs/2611.00868). See also [the two-contact argument in the author's manuscript](https://github.com/lei-yu/NoiseStability/blob/aed27057023be33200b1131b08b3fc2e7fa6afa2/NoiseStability_Half.tex#L3471-L3542).

[4] L. Yu. *Local optimality of dictator functions with applications to Courtade–Kumar and Li–Médard conjectures.* [arXiv:2410.10147](https://arxiv.org/abs/2410.10147).
