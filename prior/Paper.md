# One-sided Boolean noise stability through the eighth moment

**Proof notes · 15 December 2026**

We give a computer-assisted proof of the one-sided comparison for every real power from two through eight. The main step is to certify a moment inequality only at stationary values of the noise parameter. Differentiating puts a new signed constraint on the same variables that occur in the edge inequalities. A mixed identity couples the gradient to the posterior at the antipode. Projection on degree three supplies a further constraint. Together they close the remaining middle range with 210 rational tables. Two implementations check the new inequalities, including the infinite range of Fourier degrees. We give a small extension past eight as a separate corollary.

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

**Theorem 1.** For all such functions and all real $2\le b\le8$,
$$
\Delta_b(f,a)\ \ge\ \max\left\{S/10^6,\ \delta\, r s/160000\right\}.
$$
For $0<a<1$, equality in the comparison $\Delta_b\ge0$ holds precisely for the signed coordinate indicators. At $a=0,1$ every balanced indicator attains equality. The constants in the quantitative estimate are conservative.

**Corollary 2.** For $2\le b\le8.00003$ one has $\Delta_b\ge\delta\,rs/1500000$ with the same equality statement for $\Delta_b\ge0$. Both unstrengthened comparisons extend to balanced functions into $[0,1]$. Such a function with any fractional value gives a strict comparison for $a>0$.

The one-sided functional keeps the event $f=1$ distinguished. Knowing an inequality for the sum of the two label contributions allows a gain for one label to be offset by a loss for the other. The symmetric results of Javanmard, Mirrokni and Woodruff [1] and Chen, Watanabe and Yu [2] give context for this distinction. Yu [3] treats the one-sided problem at $7/8$ and its consequences up to order two. The present proof does not assume either symmetric endpoint theorem. In particular it makes no claim about the one-sided square root or the ninth power.

## 2. The reduction in the noise parameter

Use the normalization
$$
D(a)=128\Delta_8=F(a)-\tfrac12\mathbb E(1+h)^8,\qquad
F(a)=\tfrac14\big((1+a)^8+(1-a)^8\big).
$$
We first record the previously established estimates used here. All decimal constants in the proofs are rational. The folder `base` contains the preceding lemmas, their supporting proofs, and their exact input tables. Section 8 lists the dependencies and replay procedure. In older notes the gap sometimes has the normalization $256\Delta_8=2D$.

**Boundary estimates.** If $m\ge .60$, then $\Delta_8\ge\delta rs/51200$. More precisely $\Delta_8\ge\delta r/4000$ for $a\le .22$ and $\Delta_8\ge\delta(1-a)/25600$ for $a\ge .22$. For $m<.60$ we use the following bounds.

| Correlation | Further hypothesis | Lower bound on $D$ |
|:---|:---|---:|
| $[0,.28]$ | none | $r/20$ |
| $[.28,.37]$ or $[.945,.985]$ | none | $.00011$ |
| $[.37,.945]$ | $w\le .52$ | $.00011$ |
| $[.37,.945]$ | $w\ge .715$ | $.0064$ |
| $[.985,1]$ | none | $s/20$ |

For the remaining box we prove a conditional statement.

**Lemma 3 (stationary certificate).** If
$$
 .37\le a\le.945,\quad 0\le m\le .60,\quad .52\le w\le .715,\quad D'(a)=0,
$$
then $D(a)\ge1/1000$. Sections 3–7 prove this lemma. The first implementation gives $1/500$.

**Reduction.** Fix the entire truth table of $f$. Its $m,w$ do not vary with $a$, and $D$ is a polynomial. If $m<.60$ and $.52<w<.715$, minimize $D$ on $[.37,.945]$. The two endpoints are covered for every such function. An interior minimizer satisfies the derivative hypothesis of Lemma 3. Consequently
$$
 m<.60,\quad .28\le a\le .985\quad\Longrightarrow\quad D(a)\ge .00011 .
$$
This is a constant lower bound. We differentiate the original gap before introducing any parameter-dependent quantitative remainder. A single stationary table in isolation gives no lower bound at a nonstationary point.

## 3. A certificate that averages over Walsh degrees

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

On a closed parameter box let $l\le w\le W$ and $m_-\le m\le M$. Put $K=a\sqrt{W/s}$. For the row functions $X_i$ (distinct from the input coordinates) we need
$$
\mathbb E X_i\le\sum_{k\ge0}w_{k+1}Y_i(k).
$$
The weights sum to one by balance and Parseval. The rows numbered 0–19, 32–34 are equalities under the stationary hypothesis. The remaining active rows require nonnegative multipliers.

Let $\lambda_i$ be the table multipliers. Define
$$
P=F(a)-\tfrac14((1+u)^8+(1+v)^8)+7y+\sum_i\lambda_i X_i,\qquad
Z_k=\sum_i\lambda_iY_i(k).
$$
If the spatial test gives $P\ge T+\epsilon$ everywhere and the spectral test gives $Z_k\le T$ for every $k\ge0$, then
$$
T+\epsilon\le\mathbb E P\le D(a)+\sum_k w_{k+1}Z_k\le D(a)+T.
$$
Here $\mathbb E y=0$. The allowance $T$ is shared by the two tests and can have either sign. The argument uses no upper bound on $n$.

The crucial equality is obtained from $a\,\partial_a h=\mathcal L h$. Take
$$
X_{32}=\langle(1+h)^7(sh+j)\rangle,\qquad
Y_{32}=\tfrac12as\big((1+a)^7-(1-a)^7\big).
$$
Differentiation gives $Y_{32}-\mathbb E X_{32}=asD'(a)/4$. Thus at the required minimum the row can be used with a multiplier of either sign. The multiplier is nonzero at both ends of all 210 tables, changing sign inside three of them. Applying this identity away from stationary points without retaining the derivative would invalidate the proof.

## 4. Rows for one antipodal pair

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

## 5. Joint tests through degree four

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
The second edge identity of Section 4 gives $\mathbb E R_4=-2s\sum_i\mathbb E(D_i h)^4\le -2sr^2S_4$, using $\mathbb E[x_iD_i h(x)]=ac_i$. Subtracting $sr^2 L^4$ cancels the unknown $S_4$ in the expectation bound. The tangent inequality $w^2\ge Q(2w-Q)$ now proves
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

## 6. Spatial domain and rational certification

**Conditional first-level bounds.** The spatial test treats $L,j_E,j_O$ as unrestricted real numbers. At either input let $t_0=|h|$ and use $x=1-t_0$ as a local scalar, keeping $b_x$ as the gradient magnitude at that input. The allowed gradient satisfies $0\le b_x^2\le C$ for each of
$$
\begin{aligned}
 C_0&=1-t_0^2,\\
 C_1&=1-t_0^2-\frac{1-a}{1+a}(1+t_0)(a-t_0),\\
 C_2&=\frac{4a}{s\log((1+a)/(1-a))}\,x^2\log(2/x),\\
 C_3&=1-t_0^2-\frac{a+3/4}{1-a}(1-t_0)(t_0-a)\qquad(a\ge .4).
\end{aligned}
$$
The entropy expression at $x=0$ has value zero. Given the noisy input, the standardized coordinate residuals of the other cube point are orthonormal. Their projection energy for the Boolean output equals $b_x^2$, giving $C_0$. For the sharper first-level estimate $C_1$ and relative entropy estimate $C_2$, see the proofs in the base manuscript under “Proof of the biased estimate” and “Pointwise conditional bounds”. For $C_3$ use the complementary estimate in the base cap note, with an independent derivation in the cap review. Each bound applies for all $t_0$ in its stated parameter range. Where a correction has the wrong sign it follows from $C_0$.

The tests use separate upper chords in $a$ for these bounds. For $C_1,C_3$ convexity follows by two differentiations. For $C_2$ put $z=\operatorname{atanh}(a)$. Its scalar coefficient equals
$$
 \frac{2}{\sqrt{1-a^2}}\int_0^1\cosh(uz)\,du .
$$
The factors are nonnegative, increasing and convex on the positive half-interval. On a spatial interval the logarithmic term has the polynomial upper bound $x^2\log(2/x)\le x x_0+x^2(\log(2/x_0)-1)$ for an interior $x_0>0$. The logarithms in the tests use the odd series in $(v-1)/(v+1)$ after scaling $v$ by powers of two, with a geometric bound on the tail. Square roots are bounded by scaled integer square roots with outward rounding.

**The common polynomial on a leaf.** Here we detail the second spatial implementation. Partition $u,v$ at zero and all active cuts so that the row formulas are polynomials. On each spatial rectangle and correlation interval choose one valid upper polynomial $C$ per input. Write $b_x=\theta\sqrt C$ with $0\le\theta\le1$. This parameterization remains possible at $C=0$. Use $b_x^2=\theta^2 C$ exactly, since its coefficient can have either sign. Linear gradient terms have nonpositive coefficients in the target. There we may bound $\sqrt C$ above by $(C+c^2)/(2c)$ for a rational $c>0$. Use the chord of $K$ and an upper tangent of $Ks=a\sqrt{Ws}$, a concave function.

The resulting lower polynomial is reduced in the correlation variable to degree four. Truncate the Taylor series of $F$ at the left endpoint after degree four, retaining a lower bound because its coefficients there are nonnegative. For $a^4(1-a^2)$ use its chord plus $9(a-a_-)(a_+-a)$ as an upper bound, valid since its second derivative is at least $-18$. This quantity multiplies $-\lambda_{37}L^4$. The remaining terms, including the linearly interpolated multipliers, have degrees at most four in $a$ and at most eight in each of $u,v$.

Take Bernstein controls in degrees $(4,8,8)$ with the two $\theta$ values, $j_E,j_O,L$ held fixed. All five correlation controls must refer to the same choices of spatial leaf, caps and tangents. The code tests them together and recomputes all five after every split. The Bernstein basis is nonnegative and sums to one. In a single control the two $\theta$ penalties are separate quadratics on $[0,1]$. Round penalty coefficients upward and maximize the resulting upper bound at the endpoints and an interior vertex when appropriate. Round the maximum upward. The two $j$ variables have positive quadratic coefficients. Completing their squares leaves a polynomial of degree at most four in $L$.

To check a quartic $A L^4+B L^3+C L^2+D_1L+E_0$, use both substitutions $L=\pm v/(1-v)$ and multiply by $(1-v)^4$. The degree-four Bernstein controls are $(E_0,\pm D_1/4,C/6,\pm B/4,A)$. Subdivision into halves with nonnegative final controls suffices. A vanishing leading coefficient is handled by a separate quadratic test. No truncation of the $L$ axis occurs. Each side rounds a linear coefficient by less than $\eta=10^{-14}$. Each of $j_E,j_O$ thus costs at most $2\eta|j|\le\eta(1+j^2)$. Other integer roundings are outward. Full coefficient and scaling formulas are in the spatial notes. An exhausted subdivision budget rejects the test.

The first implementation retains degree eight in $a$. It bounds the gradient penalty by distributing nonnegative multiples of the individual caps before completing squares, and checks the final quartic by a real-root test. Its spatial partition can differ between values of $e$. Within each leaf it uses all correlation controls together. Both implementations check the same input rows with independent rational arithmetic.

## 7. Spectral bounds and finite coverage

For each box the endpoints for $a,m,w$ are stored as integers in units of $10^{-4}$, the cuts in units of $10^{-3}$ and the multiplier entries in units of $10^{-9}$. The left and right multipliers interpolate affinely in $a$ only. Their endpoint signs suffice. The six strips below are all tested over $[.37,.945]$.

| $m$ | $w$ | Number of tables |
|:---|:---|---:|
| $[0,.60]$ | $[.52,.61]$ | 43 |
| $[0,.50]$ | $[.61,.665]$ | 31 |
| $[.50,.60]$ | $[.61,.665]$ | 35 |
| $[0,.50]$ | $[.665,.715]$ | 35 |
| $[.50,.60]$ | $[.665,.69]$ | 32 |
| $[.50,.60]$ | $[.69,.715]$ | 34 |

On the unit local correlation interval the spectral expression has the form
$$
 C+(A_0+kA_1)a^{k+1}+(B_0+kB_1+k^2B_2)a^{2k}.
$$
Here $C$ distinguishes the special levels $k=0,2$ and the two remaining parities, while the other coefficients depend only on parity. All coefficients are polynomials in the local parameter once the positive exponential correction in row 30 is bounded above. Since $l-M^2>0$, the degree-50 Taylor polynomial at zero gives an upper bound by the sign of the remainder. The other implementation uses a reciprocal exponential bound. The parity-dependent terms follow immediately from the row list. For example $B_2=rs^2\lambda_{21-E}$.

For $a\le h_0<1$, choose $N\ge4$ with $h_0(N+1)\le N$. The terms $k^i h_0^{jk}$ are nonincreasing for $k\ge N$ and $0\le i\le j\le2$, $j=1,2$. Thus one can add to the two bounds on $C$ the error
$$
(\|A_0\|_1+N\|A_1\|_1)h_0^{N+1}
 +(\|B_0\|_1+N\|B_1\|_1+N^2\|B_2\|_1)h_0^{2N}
$$
using coefficient one-norms. This controls the infinite tail. For the finite levels the first implementation uses the nonnegative coefficients of $a^j$ in the unit local parameter. Truncating and rounding each coefficient down gives a lower polynomial whose error is largest at the right endpoint. Multiply each uniform error bound by the corresponding coefficient one-norm. Bound the remaining polynomial by Bernstein controls and subdivision. The independent checker reconstructs each row separately and bounds the spectral expression using a different expansion and tail cutoff. The integer formulas and termination criteria are in the spectral notes.

**Exact result.** For every one of the 210 tables, implementation A gives $P\ge T_A+1/500$ and $Z_k\le T_A$. Implementation B gives $P\ge T_B+1/1000$ and $Z_k\le T_B$. The allowances may differ between implementations. The proof needs only one matching pair of inequalities. For A the spatial subdivision uses 260,942 leaves of maximum depth 14. In 203 tables the original correlation interval suffices, five use two pieces and two use three pieces. All subdivisions use closed cells. A separate Cartesian coverage test checks 376 three-dimensional cells, 1,418 faces, 1,761 edges and 720 vertices. This completes Lemma 3.

## 8. Dependency map and replay

The auxiliary proofs are included as mathematical appendices in the archive. The boundary argument uses the following chain. Earlier conclusions that described the eighth-power problem as open refer to the state before Lemma 3.

1. For $m\ge.60$ reflect a maximizing coordinate and split the indicator into two slices. The four endpoint notes cover distances $[0,.16]$, $[.16,.18]$, $[.18,.19]$ and $[.19,.20]$. They use a small-correlation moment expansion and hypercontractive slice bounds at larger correlations. Their certificates contain 321 parameter intervals. See `base/endpoints/REPLAY8.md` and the four proofs listed there.
2. For $m<.60$ the first-level lemma gives $w\le.75$. The low and high ends are treated by the Walsh moment expansion and the high-correlation test in `base/dual/LowEight.md`, `LowEight28.md` and `HighEight.md`. Here the latter two names are in the same folder.
3. The three remaining boundary strips use 12, 59 and 8 tables in `base/Eight/frozen`. Their combined threshold is $.00010-(-.00001)=.00011$. Use the earlier row numbering only for these tables. Their analytic basis is the first-level, gradient, conditional and edge estimates in `base/Seventh/Paper.md`, the kernel note in that directory, the changes in `base/Lift/Theorem.md` and `base/Eight/Theorem.md`, and the complementary cap in `base/lead/Cap.md`. The new argument uses neither a seventh-power comparison nor a monotonicity assumption on $g$.
4. For $m<.60$ and $w\ge.715$ the first-level criterion in `base/lead/Major.md` puts the function within distance $.06$ of a signed three-variable majority. Its second part bounds gains and losses on the eight core slices using hypercontractivity. On $[.37,.945]$ the resulting bound is $\Delta_8>1/20000$. The small-coefficient exclusion is in `base/audit6/small/Maj5.md`. These arguments do not require the ninth-power conjecture.

**Replay.** From the unpacked proof folder use CPython 3.12 with assertions enabled. All four modes use the standard library. The final integer specifies the number of worker processes.

~~~text
python -B verify.py all 4
~~~

For a partial run replace `all` with `base`, `A`, `B` or `alternate`. The first runs the boundary dependencies. A uses the primary spectrum routine and the degree-eight spatial routine. B uses the independent spectrum routine and the common-tree spatial routine. The last checks closed coverage independently and reruns the alternate checks on the earlier 79 tables. The table bytes sorted by filename and concatenated have SHA-256 digest

~~~text
8d50540bbbb14bda4a2a59ead52b964f3c2305ce70019442b8ff5257304da4c4
~~~

Floating-point optimization only suggests the integers. A successful solver return, tests at sampled points and the sizes of the optimization residuals play no role in acceptance. These are computer-assisted proofs subject to the correctness of the mathematical reductions and of the verifiers. The complete argument has not been checked by a proof assistant.

## 9. Quantitative transfer

For $0<a<1$, Parseval gives
$$
 rs(1-w)\le S\le r(1-w)\le4r\delta,\qquad S\ge\delta rs/2 .
$$
For the last bound, when $m\le.72$ use $w\le.75$. Otherwise write $g=A+X_1 B$ with $\mathbb E B=m$ after a reflection. Then $w\le m^2+\mathbb E A^2\le m^2+1-m$, since $A^2=1-|B|$. Thus $\Delta_2=S/4$ is sufficient for both remainders.

We show that $\Delta_8$ is also sufficient. For the low end use $S\le r$. For the high end use
$$
S\le4\Delta_8+3s
$$
from $\mathbb E U^8\le\mathbb E U^2=(1+r-S)/4$ and $M_8=p^8+q^8\ge1-2s$. The latter follows from $M_j-M_{j+1}=pq M_{j-1}$ for $j\ge2$, starting at $M_2=1-2pq$. Hence $S\le7684\Delta_8$ at the high end. Also $S\le .75+\Delta_8$ since $s\le1-S$. In the middle range with $m<.60$, Section 2 gives $\Delta_8\ge .00011/128$. This suffices for $S/10^6$ by the last bound and for the distance term by $\delta rs\le1/8$.

For $m\ge.60$ set $C=51200$. If $r\le3/4$ use $S\le4r\delta\le16C\Delta_8$. Otherwise write the two noisy slices in a closest coordinate as $X'=1-H'$, $Y'=K'$ with $\mathbb E H'=\mathbb E K'=\delta$. The full posteriors are $pX'+qY'$ and $qX'+pY'$. With $V'=1-\mathbb E((X')^2+(Y')^2)$, expansion gives
$$
 S/2=M_2V'-4pq\,\mathbb E X'Y',\qquad
 2\Delta_8\ge M_8V'-2(1-M_8)\mathbb E X'Y' .
$$
Indeed pure eighth powers are at most squares and mixed monomials are at most $X'Y'$. Since $M_8\ge1/2$ and $M_2-M_8\le6pq$, the ratio $R=M_2/M_8$ satisfies $R\le2$ and $R-1\le3s$. Eliminating $V'$ gives
$$
 S\le4R\Delta_8+4(R-1)\mathbb E X'Y'\le(8+16C)\Delta_8 .
$$

**Interpolation.** If $V$ is equiprobable on $p,q$ and $U$ has its mean, put $D_z=\mathbb E V^z-\mathbb E U^z$. For $2<z<b$ and $0<p<q<1$, match the values and first derivatives of $t^z$ at both nodes by $P_0(t)=A+Ct+Bt^2+Dt^b$. Uniqueness and existence follow because a nonzero homogeneous solution with two double zeros would require two distinct zeros of its second derivative, affine in $t^{b-2}$. If that derivative vanishes identically the affine solution must also vanish.

By Rolle's theorem $R_0=P_0-t^z$ has a second derivative with two zeros between the nodes. As a function of $t^{b-2}$ that derivative is affine minus a strictly concave positive power times a positive constant. The secant of that power through the two roots has strictly positive intercept and slope. Thus $B,D>0$, and $R_0''$ has successive signs $+,-,+$. It follows that $R_0\ge0$ outside the nodes by convexity and also between them, since an additional zero would force a third zero of the second derivative. Now $A\ge0$ and convexity on $[0,p]$ gives $A+pC\le0$. Hence $A+C\le0$, so $P_0(1)\ge1$ implies $B+D\ge1$. If both endpoint gaps are nonnegative this proves
$$
 D_z\ge B D_2+D D_b\ge\min(D_2,D_b).
$$
This is a quantitative version of the two-contact interpolation method [3]. It proves Theorem 1 for all real powers in its interval. The distance term gives the interior equality statement. For $a=0,1$ evaluate directly.

A balanced function into $[0,1]$ is a convex combination of balanced indicators. Indeed a fractional vertex of this slice of the box would have at most one fractional coordinate, impossible because its coordinate sum is an integer. For $a>0$ the noise operator is invertible on the finite cube. Strict convexity of $t^b$ then gives strict inequality for every nontrivial mixture of distinct indicators. At $a=0$ all these functions give equality.

## 10. A short extension beyond eight

We prove Corollary 2 without further optimization. Fix $\eta=3/100000$, $b=8+\eta$ and $V=(1+ag)/2$, which is equiprobable on $p,q$. Work first in the interior. Put $R(t)=t^8(1-t^\eta)$. The inequality $-t\log t\le1-t$ gives $0\le R(t)\le\eta t^7(1-t)$. With $x=pq=s/4$,
$$
\Delta_8-\Delta_b=\mathbb E[R(V)-R(U)]
 \le\tfrac12\eta x(p^6+q^6)\le\min(2\eta/81,\eta s/8).
$$
Here $x(p^6+q^6)\le x(1-3x)^2\le4/81$ for $0\le x\le1/4$.

For small $a$ use $A=56/[b(b-1)]$ and $J(t)=At^b-t^8$. Then $0\le-J''(t)=56t^6(1-t^\eta)\le56\eta t^5(1-t)\le4\eta$. The tangent bound at $V$ and balance give
$$
\Delta_8-A\Delta_b
 \le \tfrac14(J'(p)-J'(q))(a-\mathbb E gh)
 \le\eta S .
$$
The last inequality uses $a(a-a^d)\le r-r^d$ on each nonconstant Walsh level.

For $m\ge.60$ at larger $a$ we retain the distance factor. Write $V_t=t(1-H')+(1-t)K'$ for $t=p,q$, with the two random variables from Section 9. If $V_t\ge t$, then $R(V_t)\ge(1-K')R(t)$ since $1-V_t\ge(1-t)(1-K')$ and $R(v)/(1-v)$ is increasing. Indeed it is the integral of $\eta v^8(v+(1-v)y)^{\eta-1}$ over $0\le y\le1$, an increasing integrand in $v$.

If $V_t\le t$, set $u=V_t/t\ge1-H'$. Concavity of $v^\eta$ shows that $(1-v^\eta)/(1-v)$ is decreasing, hence
$$
\frac{R(V_t)}{R(t)}\ge u^8\frac{1-tu}{1-t}
=1-(1-u)\left(\sum_{i=0}^7 u^i-\frac{t}{1-t}u^8\right).
$$
Let $C_t$ bound the bracket from above. Combining the two cases, $\mathbb E R(V_t)\ge[1-(C_t+1)\delta]R(t)$. Take $C_p=8$. For $q<.88$ use $C_q=8$, so $9(p^6+q^6)\le9(.88)^5<5$. For $q\ge .88$, the ratio $q/p$ is at least seven. The chord in the exponent on $[1,8]$ gives $\sum_{i=1}^7 u^i\le4u+3u^8$. Thus the bracket is at most $1+4u-4u^8\le4$, by maximizing at $8^{-1/7}<6/7$. Take $C_q=4$. Then $9p^6+5q^6\le5$. In either case
$$
 \Delta_8-\Delta_b\le5\eta\delta s/8 .
$$

For $m\ge.60$ and $a\le .22$ we have $A\Delta_b\ge(1/4000-4\eta)\delta r$. For $a\ge.22$ in the same case use $\Delta_b\ge(1/51200-5\eta/8)\delta s=\delta s/1280000$. For $m<.60$ the small and large ends give $(1/2560-\eta)r$ for $A\Delta_b$ and $(1/2560-\eta/8)s$ for $\Delta_b$. In the middle
$$
\Delta_b\ge .00011/128-2\eta/81=41/345600000>1/12000000 .
$$
All five bounds imply $\Delta_b\ge\delta rs/1500000$, as $0<A<1$ and $\delta rs\le1/8$. Section 9 transfers the result to the entire interval, and evaluation gives the endpoints. This proves Corollary 2.

## 11. Scope and references

The stationary argument is specific to a gap whose endpoints are already controlled uniformly for each fixed function. The new constraint is an equality about the noise derivative. It does not force arbitrary candidate laws to be realizable Boolean posteriors. We make no inference of a counterexample from failure of a relaxation.

For the right endpoint of the one-sided interval beginning at two, Corollary 2 gives a lower bound. A previous independently verified example is three-variable majority at $p=.2506497395$ and $b=9.861349946653405$. Its gap is strictly negative. The short dyadic checker and the separate series checker are included in the archive. Run `python -B base/lead/short.py` and `python -B base/nine/witness9.py` separately for this upper bound. Thus for the supremum $b_*$ of exponents up to which the comparison holds universally,
$$
 8.00003\le b_*<9.861349946653405 .
$$
The strict upper bound uses continuity at the negative example. Neither that example nor the present proof determines $b_*$. The low-order critical exponent is a different problem.

[1] A. Javanmard, V. Mirrokni and D. P. Woodruff. *A proof of the symmetric q-stability conjecture for Boolean functions on [1/2,9].* [arXiv:2612.11578](https://arxiv.org/abs/2612.11578).

[2] J. Chen, S. Watanabe and L. Yu. *Symmetric noise stability on the hypercube, order 1/2.* [arXiv:2612.13118](https://arxiv.org/abs/2612.13118).

[3] L. Yu. *Noise stability on the hypercube, order 7/8.* [arXiv:2611.00868](https://arxiv.org/abs/2611.00868). See also [the two-contact argument in the author's manuscript](https://github.com/lei-yu/NoiseStability/blob/aed27057023be33200b1131b08b3fc2e7fa6afa2/NoiseStability_Half.tex#L3471-L3542).

[4] L. Yu. *Local optimality of dictator functions with applications to Courtade–Kumar and Li–Médard conjectures.* [arXiv:2410.10147](https://arxiv.org/abs/2410.10147).

