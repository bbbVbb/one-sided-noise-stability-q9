# One-sided noise stability of balanced Boolean functions through order nine

**Fangge Cui**

Proof notes · 15 December 2026

We give a computer-assisted proof of a one-sided moment comparison on every finite uniform Boolean cube. The principal estimate is at order nine. It uses a derivative identity for a fixed truth table, common projections of the two coordinate slices, and a bound coupling the first absolute moment of a Rademacher sum to its fourth moment. The accompanying technical appendices and finite certificates form part of the proof.

## 1. The comparison

Let $X$ be uniform on $\{-1,1\}^n$, $1\le n<\infty$. Given $X$, independently retain the sign of each coordinate with probability $(1+\rho)/2$ and reverse it otherwise to obtain $Y$. Write $T_\rho f(X)=\mathbb E[f(Y)\mid X]$. Set
$$
 a=|\rho|,\quad p=(1-a)/2,\quad q=1-p,\quad r=a^2,\quad s=1-r .
$$
For an indicator $f$ with $\mathbb E f=1/2$ let
$$
 g=2f-1,\quad h=T_ag,\quad U=(1+h)/2,\quad
 \Delta_b=(p^b+q^b)/2-\mathbb E U^b .
$$
Write $g_d$ for the projection on Walsh degree $d$, $\mu_d=\|g_d\|_2^2$ and
$$
 c_i=\mathbb E gX_i,\quad L=g_1=\sum_i c_iX_i,\quad
 w=\mu_1,\quad m=\max_i|c_i|,\quad \delta=(1-m)/2.
$$
Thus $\delta$ is the least disagreement probability with a signed coordinate indicator. Reflection gives $T_{-a}f(x)=T_af(-x)$.

**Theorem.** For every such indicator, every $-1\le\rho\le1$ and every real $2\le b\le9$,
$$
 \Delta_b\ \ge\ \frac{\delta a^2(1-a^2)}{320000}.
$$
For $0<a<1$, equality in $\Delta_b\ge0$ holds exactly for signed coordinate indicators. At $a=0,1$ all balanced indicators give equality. The inequality $\Delta_b\ge0$ also holds for balanced $[0,1]$-valued functions, strictly for non-indicators if $a>0$.

This theorem establishes the range $2\le b\le9$ of Yu's asymmetric stability conjecture [4, Conjecture 1.3] [5, Conjecture 1]. It controls the assigned output label separately. Applying it also to $1-f$ and adding gives the corresponding symmetric comparison. A bound on the sum alone permits a loss for one label to compensate for a gain for the other. The symmetric results [1,2] provide context. The proof is independent of symmetric extremal theorems.

All terminating decimals are rational constants. Sections 2–8 prove the ninth moment and Section 9 gives interpolation. The article specifies the mathematical reductions and the dependencies of each computation. The technical files named below give the remaining formulas, bounds and proofs of the verification procedures. No monotonicity or self-duality hypothesis is imposed.

## 2. The global minimum argument

The function to minimize is the polynomial
$$
 D(a)=256\Delta_9=\frac{(1+a)^9+(1-a)^9}{4}
             -\frac12\mathbb E(1+h)^9.
$$
Throughout the minimization fix the entire function $g$. In particular $m,w$ do not change with $a$. Our estimates give the following three assertions.

* For $m\ge.60$, $\Delta_9\ge\delta rs/102400$ on the entire interval.
* For $m\le.60$, we have $D\ge.01r$ on $[0,.28]$ and $D\ge.05s$ on $[.99,1]$.
* For $m\le.60$ and $.28<a<.99$, any point with $D'(a)=0$ satisfies $D(a)\ge.0001$.

For $m\le.60$ take one minimum on $[.28,.99]$. The endpoint values are at least $.000784$ and $.000995$. At any other minimizer the ordinary derivative vanishes, including at a boundary between certificate regions. It follows that $D\ge.0001$ on this whole interval. Since $\delta rs\le1/8$,
$$
 \Delta_9\ge1/2560000\ge\delta rs/320000 .
$$
The two outer estimates imply the same last bound. This proves the endpoint theorem from the three assertions. In particular a stationary estimate restricted to a smaller interval has never been used as a boundary value.

**Partition for the third assertion.** The low and high exterior tables handle $[.28,.425]$ and $[.945,.99]$. On $[.425,.945]$ use the following list, with shared endpoints included.

| Function parameters | Correlations | Proof |
|:---|:---|:---|
| $w\le.52$ | $.425$ to $.945$ | Section 4 |
| $.40\le m\le.60$ | $.425$ to $.945$ | Section 5 |
| $.30\le m\le.40,\ w\ge.52$ | $.425$ to $.945$ | Section 5 |
| $m\le.30,\ w\ge.52$ | $.425$ to $.85$ | Sections 6–7 |
| $m\le.30,\ w\ge.52$ | $.85$ to $.945$ | Section 8 |

The bounds on possible values of $w$ used in this list follow from first-level estimates. In particular $m\le.30$ implies $w<.677$. We check the parameter sets as closed boxes and only enlarge the true domain in using this cutoff.

## 3. Coordinates, majority and the two ends

Here and below a referenced computation is invoked with its accompanying proof. The file `Background81.md` records the original reductions. Only the ordinary ninth-power formulas there are needed. Its auxiliary approximation for a different exponent plays no role.

**Large coefficient.** By `near9/Near9.md`, $\Delta_9\ge\delta rs/102400$ for $m\ge.70$ and also for $m\ge.60$ when $a\le.28$. In the latter range $D(.28)\ge.0036\delta$. In $.60\le m\le.70$ we have $\delta\in[.15,.20]$. By `rev9/High.md`, $\Delta_9\ge\delta(1-a)/500$ for $a\ge.93$. For $\delta\in[.15,.18]$ and $.28\le a\le.32$ use $\Delta_9\ge\delta(1-a)/51200$ from `rev9/Patch.md`.

Minimize $D$ on $[.28,.93]$. The preceding estimates apply at both ends and throughout the last small rectangle. At all other interior minima, the 74 boxes of `nearjoint/NearJoint.md` give $D\ge.001$. They cover $\delta\in[.15,.18]$ from $.32$ and $\delta\in[.18,.20]$ from $.28$, both through $.93$. Consequently $D\ge.0034\delta$ throughout. These estimates imply the first assertion in Section 2, since $rs\le1/4$ and $rs\le2(1-a)$.

**First-level bounds.** For $m\le.72$ we use $w\le.75$ from `high/HighNine.md`. Write $e$ for the even part of $g$. We also use
$$
\begin{aligned}
m\le.30&\ \Longrightarrow\ w+.20\mathbb E e^2<.677,\\
m\le.35&\ \Longrightarrow\ w<.6875,\\
m\le.40&\ \Longrightarrow\ w\le45/64.
\end{aligned}
$$
These follow from `prior/audit6/small/Bands.md` and its rational checker. They exploit $\mathbb E\cos(tL)=\prod_i\cos(tc_i)$ and the discrete possible values of the odd part of $g$. The last bound is also available for $m\le.42$.

One ingredient explaining the first estimate is the global support inequality
$
 \cos t\ge\cos u+\frac{\sin u}{2u}(u^2-t^2),\qquad 0<u\le\pi/2.
$
It follows from monotonicity of $\sin t/t$ up to $\pi$ and the lower bound on the slope of the quadratic correction thereafter. For $m\le.50$ take $t=\pi(L-g)$ and $u=\pi/2$. The expectation of the left side is $-\prod_i\cos(\pi c_i)\le0$, whereas $\mathbb E(L-g)^2=1-w$. This gives $w\le.75$. Above $.50$ remove the largest coordinate first and use that the residual conditional mean takes values in $\{-1,0,1\}$, as detailed in the same appendix.

**Ends.** For $m\le.60$ the second assertion is exactly the pair of estimates in `low/LowNine.md` and `high/HighNine.md`. In particular the latter uses $512\Delta_9\ge.1s$. On $[.28,.425]$ and $[.945,.99]$ the eight lower and 32 upper tables give $D\ge.0001$ at stationary points. Both include the entire box $0\le m\le.60,\ 0\le w\le.75$. The proof principle for these tables is given next.

The small-$a$ calculation controls $512\Delta_9/r$ after removing the vanishing factor. It uses 35,278 accepted boxes. The large-$a$ calculation controls $512\Delta_9/s$ using a restriction on $2w+\mu_2-.76\mu_4$ and a separate estimate for the tail of degrees. Both calculations include the required limiting cases by continuity of the original polynomial.

## 4. Why a derivative row helps

Let $D_i h(x)=(h(x)-h(x^{\oplus i}))/2$, where the superscript flips coordinate $i$, and put
$$
 \mathcal N=\sum_i D_i,\quad j=s(\mathcal N-I)h,\quad
 B(x)^2=(s/r)\sum_i(D_i h(x))^2.
$$
Here $I$ is the identity. On degree $d$ the multipliers of $h$ and $j$ are $a^d$ and $(d-1)sa^d$. Since $a\partial_a h=\mathcal Nh$, direct differentiation gives
$$
 Y-\mathbb E X=\frac{2as}{9}D'(a),\qquad
 Y=\frac{as}{2}\big((1+a)^8-(1-a)^8\big),\quad
 X=(1+h)^8(sh+j).
$$
Both powers in the derivative are eighth powers. The sign of the right side is important for the transfer in Section 8.

Consider the pair $x,-x$. Write $g=e+o,\ h=y+z,\ j=j_E+j_O$ in even and odd parts. Thus the two posteriors in sign units are $u=y+z,v=y-z$. Choose the orientation $o=1-e^2$ with $e\in\{-1,0,1\}$. If $e=0$ both orders of $u,v$ are checked. The same $L$ changes to $-L$ on reflection. The spatial expression is
$$
 \frac{(1+a)^9+(1-a)^9-(1+u)^9-(1+v)^9}{4}
 +7y+\sum_i\lambda_i X_i .
$$
The first term averages to $D$, and $\mathbb E y=0$. Here $X_i$ denotes a test row, distinct from a coordinate of the input. Rows are invariant pair averages. Inequality rows have nonnegative multipliers. Equality rows may have either sign. The derivative row is numbered 32. For any table, one part of the certificate bounds this expression below by $T+\eta$ on the relaxed spatial domain. The other bounds $\sum_i\lambda_i\mathbb E X_i$ above by $T$ at stationarity. The same multipliers are used on both sides. Without stationarity the resulting inequality is
$$
 D(a)-\lambda_{32}\frac{2as}{9}D'(a)\ge\eta .
$$
For the basic rows, gradient estimates and cuts use Sections 4–7 of `Background81.md` with $R(t)=(1+t)^9$ and divisor nine. In Sections 6–7 below row 23 is activated and priced separately, and the hinge rows follow the extra projection rows. In particular $B^2\le1-h^2$ by conditional Bessel, and the local improvements to this bound use the biased product measure.

For example, put $G=\sum_i(D_i h)^2$ and $H=1-h^2-sG/r$. The following cubic relation constrains skew posteriors,
$
 \mathbb E[2rhH+(1+r)h^3+jh^2]=0.
$
Indeed for $h=A+X_i C$, with $A,C$ independent of $X_i$, averaging over that sign gives $\mathbb E_{X_i}h^2D_i h=2AC^2$. Thus $2\mathbb E hG=\mathbb E h^2\mathcal Nh$. Substitution and $\mathbb E h=0$ prove the relation. Another useful equality is $\mathbb E L^2(y-re)=0$, since $L^2$ has only degrees zero and two. These relations prevent the optimizer from choosing skewness and gradients independently.

For $w\le.52$ the 14 central diagonal tables cover $[.425,.685]$ and the 53 additional tables of `high/joint` cover $[.68,.945]$. The latter retain seven adjacent-level products, described in Section 6 and `spectrum/Adjacent.md`. The respective values of $\eta$ are $.0001$ and $.001$.

## 5. A coordinate shared by two slices

After a signed permutation let $c_1=m$. Write $f_-=k,\ f_+=1-l$ as functions of the remaining coordinates. Both $k$ and $l$ are indicators of mass $\delta$. Neither containment nor disjointness is assumed. With $K=T_a k,\ H=T_a l$, the two full posteriors are
$$
 P=qK+p(1-H),\qquad Q=pK+q(1-H).
$$
In particular $D=128(p^9+q^9-\mathbb E[P^9+Q^9])$. The slice derivative test differentiates both the mixing weights and the two noisy slices. Its normalization by $p^9+q^9$ is accounted for before the stationary row is used.

The first-level polynomial on the remaining coordinates is $L_0=(k-l)_1$, since the conditional mean of $g$ over the first sign is $k-l$. Hence
$$
 \|L_0\|_2^2=w-m^2 .
$$
The same linear form tests both slices and their noisy derivatives. For instance with $V=\|L_0\|_2^2$, orthogonality gives
$$
 \|(L_0^3)_3\|_2^2=6(V^3-3V\sum_{i>1}c_i^4+2\sum_{i>1}c_i^6).
$$
Products with $L_0$ couple adjacent degrees. Keeping the two slices together gives a block tridiagonal quadratic form. The proof of the block bound, including its infinite tail, is in `orbitplus/Block.md`. The upper bound for each fixed density range and the spatial test are in `nearjoint/Adjacent40.md` and its predecessors. The spatial test includes all four values of $(k,l)$.

**Medium coefficients.** For $.30\le m\le.40$ use 133 boxes of `rev9/m30/Thirty.md` on $.52\le w\le.65$ and 85 of `dual/High30.md` above $.65$. The bounds in Section 3 place $w$ below $.688$ up to $m=.35$ and below $.704$ thereafter. All 218 boxes give $D\ge.001$ at stationary points over $[.42,.945]$.

For $.40\le m\le.60$ and $.42\le a\le.80$ use the three sets of 49, 33 and 49 boxes, in order of increasing $m$, in `Adjacent40.md`, `Projection50.md` and `Projection55.md` under `nearjoint`. They give $D\ge.001$ at stationary points for $m\in[.40,.50], w\le.70$, for $m\in[.50,.55], w\le.69$, and for $m\in[.55,.60]$ with no extra restriction.

For either omitted high-$w$ case, `major/Major.md` puts the function within distance $.07$ or $.08$, respectively, of a signed three-bit majority. Its direct estimate is $\Delta_9>10^{-6}$ here, so $D>.000256$. Finally for $a\in[.80,.945]$ the direct tables in `rev9/band40/Whole.md` and `rev9/Band.md` give $D\ge.001$ on $[.40,.50]$ and $[.50,.60]$, respectively.

## 6. A joint Gram matrix for small coefficients

Suppose $m\le.30$ and $.52\le w\le.677$. Use the whole cube and its antipodal pairs. Split multiplication by $L$ into its raising and lowering parts $\mathcal U,\mathcal V$, which are adjoints. At degree $d$ put
$$
 G_d=g_d,\quad P_d=\mathcal U g_{d-1},\quad R_d=\mathcal V g_{d+1}.
$$
Absent levels are zero. Products with the original function, its noisy version and its derivative have degree-$d$ projections
$$
\begin{aligned}
 M_d&=P_d+R_d,\qquad H_d=a^{d-1}P_d+a^{d+1}R_d,\\
 J_d&=s((d-2)a^{d-1}P_d+d a^{d+1}R_d).
\end{aligned}
$$
They are respectively $(Lg)_d,(Lh)_d,(Lj)_d$. At degree zero the values are $w,aw,0$. For $d>0$ all pairings use one positive semidefinite Gram matrix of $(G_d,P_d,R_d)$. Thus terms such as $\mathbb E L^2y j_E$ are sums of $\langle H_d,J_d\rangle$ over odd $d$. In addition $P_2=(L^2)_2$ gives
$$
 \mathbb E L^4=w^2+\|P_2\|^2,\quad
 \mathbb E L^3 o=w^2+\langle P_2,M_2\rangle,\quad
 \mathbb E L^2 e=\langle P_2,G_2\rangle .
$$
Adjointness links consecutive blocks by $\langle G_d,R_d\rangle=\langle G_{d+1},P_{d+1}\rangle$. Also $\sum_{d\ \mathrm{odd}}\langle G_d,M_d\rangle=\mathbb E oLe=0$ by Booleanity. Multiplication by $L$ changes the degree by exactly one. This gives the seven additional pairings
$$
 L(oy,ez,oj_E,ej_O,yz,zj_E,yj_O)
$$
with the first edge subtracted as in `spectrum/Adjacent.md`. For the low-weight branch the seven coefficients combine into a scalar tridiagonal bound by Cauchy–Schwarz. The present branch retains the common vectors.

For any upper bound $W$ on $w$, Cauchy–Schwarz on the output coefficients gives $\|\mathcal Ug_d\|^2\le(d+1)W\mu_d$. Adjointness gives $\|\mathcal Vg_d\|^2\le dW\mu_d$. The difference of these squared norms is exactly
$$
 w\mu_d-2\sum_{|A|=d}\widehat g(A)^2\sum_{i\in A}c_i^2 .
$$
Indeed the terms changing two distinct coordinates cancel in the commutator. The proof and use of these constraints, including degree zero and the tail, are specified in `red/ConeReview.md` and `spectrum/PowerC.md`.


**A localized second-level bound.** In a band $l\le w\le W$ with $m\le M$, put $t_*=3(l+W)-4M^2$ and $B_*=W(3(W-l)+4M^2)$. Only degree two contributes to
$$
 \mathbb E[L^4(y-r^2e)-rs\, t_* eL^2]=rs\langle G_2,(L^4-t_* L^2)_2\rangle.
$$
The projection on the right has coefficients $2c_i c_j(6w-t_*-4(c_i^2+c_j^2))$ for $i<j$. Its squared norm is at most $2B_*^2$. Thus either sign of the expectation is bounded above by $rs(\mu_2/(2v)+vB_*^2)$ for every $v>0$. This is the content of rows 66–73 in the next calculation.

## 7. A common fourth moment

The crucial improvement in the middle range is to keep the same fourth moment in two bounds. Let $m\le M=.30$, $0<l\le w\le W$, $S_j=\sum_i|c_i|^j$, $R=M^2w-S_4$ and $c_0=.797885$. Define
$$
\begin{aligned}
 T(x)={}&1/4+x^2/8+.798x\exp(-1/(2x^2))\\
 &+.798\cdot.858\left(2\exp(-\pi^2/(16x^2))/\pi^2
       +1.773x(.08+.18x^2)\right).
\end{aligned}
$$
The following estimate keeps the slack $R\ge0$,
$$
 \mathbb E|L|\le c_0\big(\sqrt w+M^2 T(M/\sqrt l)/\sqrt w\big)-2\gamma R,
 \qquad \gamma=\frac{c_0}{8W^{3/2}}\left(1+\frac{M^2}{2W}\right).
$$
To see its origin, choose $i$ with probability $c_i^2/w$ and add independent uniform noise on $[-|c_i|,|c_i|]$ conditional on this choice. The absolute moment increases weakly. Omit zero coefficients and take each sinc factor at zero by continuity. The new characteristic function is
$$
 P(t)Q(t)=\prod_i\cos(c_it)\sum_i\frac{c_i^2}{w}\frac{\sin(c_it)}{c_it}.
$$
Integrate $2(\exp(-wt^2/2)-PQ)/(\pi t^2)$ for $t>0$ to compare with the Gaussian. The integral up to $1/m$ costs at most $c_0(S_4/(4w^{3/2})+S_6/(8w^{5/2}))$. Use $S_6\le M^2S_4$ and retain the saving from $R$. For the remaining frequencies the sine factors suppress large cosine products. See `low/m10/FirstLevel.md` for the integral bound and `spectrum/PowerD.md` for the substitution.

Let $A(w)$ bound the expression before subtracting $2\gamma R$. Use the midpoint tangent to $\sqrt w$ and either $1/\sqrt l$ or the endpoint chord for $1/\sqrt w$. Since $\mathbb E L^4=3w^2-2M^2w+2R$, for $0\le\lambda_{35}\le\gamma\lambda_{23}$ we obtain
$$
 \lambda_{23}\mathbb E|L|+\lambda_{35}\mathbb E L^4
 \le \lambda_{23}A(w)+\lambda_{35}\big(3((l+W)w-lW)-2M^2w\big).
$$
The right side is affine in the true $w$. Both multiplier conditions hold at both ends of each table, hence throughout. The 35 type E tables also use the nonnegative slack $.677-w-.20\mathbb E e^2$ of Section 3. It changes only the spectral test. Together with 95 type D tables these cover 225 closed cells over $[.425,.85]$ with $\eta=.0001$.

The spatial proof completes squares in the two derivative variables and controls quartics on both half-lines in $L$. The spectral proof checks principal minors of finite Bernstein controls and bounds the infinite tail by a Schur complement. See `center/powerC.md`, `spectrum/PowerC.md` and `spectrum/PowerE.md`. The tests concern intervals of correlations and all Walsh degrees.

## 8. Gradients at high correlations

For $m\le.30$, $.52\le w\le.677$ and $.85\le a\le.945$ the four proofs in `span9/KLSN.md` give $D>.01$ at every stationary point. They split at $w=.61$ and $a=.88$. An extra irrelevant bit allows two-slice formulas to be used with zero coefficient in that slot. No assumption about a zero coefficient of the given function is needed.

Fix the input $x$. Expectations in this paragraph are conditional on it. Put $\xi_i=(Y_i-ax_i)/\sqrt s$ for noise with correlation $a$. Then
$$
 \mathbb E g(Y)\xi_i=(\sqrt s/a)x_iD_i h(x).
$$
Choose signs of $d_i=\pm c_i/\sqrt w$ so that $d_i\mathbb E g(Y)\xi_i\ge0$. For $Z=\sum d_i\xi_i$, independence gives mean zero, variance one and
$$
 \mathbb E Z^4\le K_4=3+(4/s-6)_+m^2/w,\qquad
 |\mathbb E Z^3|\le 2am/\sqrt{sw}.
$$
Indeed $\mathbb E\xi_i^4=4/s-3$ and $\mathbb E\xi_i^3=-2ax_i/\sqrt s$. If $I$ indicates the less likely sign of $g(Y)$, write $\beta=\mathbb E I=(1-|h|)/2$. Applying Cauchy–Schwarz to $I-\beta,Z^2-1$ and then to $I,IZ$ gives
$$
 \frac{\sum_i|c_iD_i h(x)|}{a\sqrt{w/s}}=2|\mathbb E IZ|
 \le 2\sqrt{\beta\left(\beta+\sqrt{\beta(1-\beta)(K_4-1)}\right)} .
$$
This constrains the gradient where one output is rare. See `span9/Four.md` and the skewness refinement in `flipplus/S85.md`.

**Transfer.** Each center gives $D(a_i)-\kappa_iD'(a_i)\ge b_i$ for the entire assigned weight interval. Between adjacent centers $l,r$ put $d=r-l$. The checks give $\kappa_l>0$ and $0<d\le\kappa_r$. For a stationary point $a_*=l+td$ take the nonnegative weights
$$
 A=(1-t)(\kappa_r-(1-t)d/2),\qquad B=t(\kappa_l+td/2).
$$
In the two Taylor expansions at $a_*$ the coefficients of $D''(a_*)$ are $dB,-dA$. Weighting by $A,B$ cancels this unknown term exactly. Here $A+B>0$. The integral remainder at displacement $u$ is
$$
 \int_0^u ((u-v)^2/2-\kappa_i(u-v))D'''(a_*+v)\,dv .
$$
Bounding these integrals on closed subintervals gives the claimed lower bound. The last short extension to $.945$ uses a one-sided derivative estimate. The four explicit calculations are in `low/m10/N.md`, `span9/HighL.md`, `flipplus/S85.md` and `span9/HighK.md`. This finishes the stationary estimates and the proof at nine.

## 9. The intervening real powers and equality

By Parseval and the absence of the constant coefficient,
$$
 4\Delta_2=r-\mathbb E h^2
 =\sum_{d\ge2}(r-r^d)\mu_d\ge rs(1-w).
$$
For $m\le.72$ use $w\le.75$ and $\delta\le1/2$. Otherwise after orienting the first coordinate write $g=A+X_1 B$ with $\mathbb E B=m$. Since $A^2=1-|B|$,
$$
 w\le m^2+\mathbb E A^2\le m^2+1-m,\qquad 1-w\ge2m\delta .
$$
Thus in all cases $\Delta_2\ge\delta rs/8$.

**Two contacts.** Let $2<b<9$, $0<a<1$ and $V$ have equal masses at $p,q$. Adapt the two-contact comparison of [3]. Match the values and first derivatives of $t^b$ at both $p,q$ with
$$
 P(t)=A+Ct+Bt^2+Ft^9 .
$$
A homogeneous solution has double zeros at the two nodes. Its second derivative is affine in $t^7$ and has two distinct positive zeros by Rolle's theorem, so must vanish identically. The remaining affine function vanishes as well. This proves invertibility.

For $R=P-t^b$, the function $R''$ has at least two roots between the nodes. In the variable $x=t^7$ it is
$$
 2B+72Fx-b(b-1)x^{(b-2)/7}.
$$
The secant of this strictly concave power, including its positive factor, through two positive arguments has positive slope and intercept. Hence $B,F>0$. The signs of $R''$ are successively positive, negative and positive. Convexity outside the nodes and tangency give $R\ge0$ there, and $R$ is positive just inside both nodes. An additional zero between them would force a third zero of $R''$. Thus $R\ge0$ on $[0,1]$.

In particular $A\ge0$. Convexity on $[0,p]$ gives $A+pC\le R(p)=0$, hence $A+C\le0$. Since $P(1)\ge1$ it follows that $B+F\ge1$. The means of $V,U$ coincide, so
$$
 \Delta_b\ge\mathbb E P(V)-\mathbb E P(U)
 =B\Delta_2+F\Delta_9\ge\min(\Delta_2,\Delta_9).
$$
This proves the claimed quantitative bound. It is positive for $0<a<1$ unless $\delta=0$. Direct substitution gives all the stated equalities.

The balanced slice of the unit box has only indicator vertices. Two fractional entries could be perturbed oppositely, and a single fractional entry is impossible because the sum is an integer. For $a>0$, $T_a$ is invertible. Strict convexity of the power therefore gives the claimed strict comparison for nontrivial convex combinations of distinct balanced indicators.

## 10. Reproduction and scope

**Verification.** Extract the accompanying archive. From its root run

~~~text
python -B verify.py all 4
~~~

The last number is the worker count. The reference environment uses Python 3.12.14 with NumPy 2.3.5 and Node.js 24.22.3 on the executable path. Assertions must be enabled. No optimization software is needed. The final line must read `PASS ALL SEVEN STAGES`. See `README.md` for a map of the proofs, each verification stage, the checksums and verification logs.

The mathematical argument uses the analytic lemmas in the technical appendices and the finite inequalities verified by the programs. Most calculations use integers or rationals. For the NumPy kernels see the integer size bounds in `nearjoint/NearJoint.md` and `red/Projection40Review.md`. Some spatial tests use outward interval enclosures with binary64 arithmetic in Node.js. Their validity depends on the rounding rules described in `near9/StrictSpace.md` and the associated checks. Floating-point optimization was used to find multipliers. Only the verified inequalities enter the proof. The program does not mechanically derive all analytic lemmas from axioms.

The additional audits include separate derivations, parameter coverage checks, implementation reviews and selected independent computations. The scope of each is recorded individually. In particular rerunning the package checks reproducibility but would reproduce a shared error in the underlying mathematics or code. The present work has no complete formal verification or independent external referee report.

**How far can the interval go?** Let $b_*$ be the supremum of endpoints of universal comparison intervals beginning at two. The result above and an earlier three-bit majority witness give
$$
 9\le b_*<9.861349946653405 .
$$
For that majority at flip probability $.2506497395$, the comparison at the displayed upper endpoint fails strictly. A separate command `python -B prior/lead/short.py` verifies the witness using integer square roots, directed bounds on repeated radicals and all eight posteriors. Strict failure persists on an open interval by continuity, giving the strict upper bound. This witness is independent of the proof through nine. It does not determine $b_*$.

**References**

[1] A. Javanmard, V. Mirrokni and D. P. Woodruff. *A proof of the symmetric q-stability conjecture for Boolean functions on [1/2,9].* [arXiv:2612.11578](https://arxiv.org/abs/2612.11578).

[2] J. Chen, S. Watanabe and L. Yu. *Symmetric noise stability on the hypercube, order 1/2.* [arXiv:2612.13118](https://arxiv.org/abs/2612.13118).

[3] L. Yu. *Noise stability on the hypercube, order 7/8.* [arXiv:2611.00868](https://arxiv.org/abs/2611.00868). See also the two-contact argument in [*Noise stability on the hypercube, order 1/2*](https://lei-yu.github.io/NoiseStability_Half.pdf).

[4] L. Yu. *Local optimality of dictator functions with applications to Courtade–Kumar and Li–Médard conjectures.* [arXiv:2410.10147](https://arxiv.org/abs/2410.10147).

[5] L. Yu. *On the Φ-stability and related conjectures.* [arXiv:2104.08740v1](https://arxiv.org/html/2104.08740v1).
