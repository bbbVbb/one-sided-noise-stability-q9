# A rational spatial verifier for the stationary ninth-order certificates

## Scope and interface

Spatial.py implements the original round-three version 1 table format with the order-nine rows from lead/nine.py. Its SHA256 is 3158ABFDB1A6D8A61BEAC5F42F85182456181AC680330E0597408500ABDDD3CB. The module uses the Python standard library. Its only floating-point operations are for printing elapsed time in the command-line entry point.

The input table has integer endpoints for \(a,m,w\) in units of \(10^{-4}\), integer cut locations in units of \(10^{-3}\), and two lists of integer multipliers in units of \(10^{-9}\). Each actual multiplier \(p_i\) interpolates affinely in \(a\) between its endpoints. The correlation interval lies strictly inside \((0,1)\). A singleton is permitted if both multiplier lists agree. Both weight and maximum intervals lie in \([0,1]\). The checker enforces the required signs, positive quadratic coefficients \(p_{20},p_{21}\), and zeros in rows 22, 23, 26, 27, 28, 31. The signs of rows 32, 33, 34 are unrestricted. All positions start at zero.

Given an integer or Fraction threshold \(T\), a successful call to verify(t,T) proves the pointwise inequality
\[
 P=F-\tfrac14[(1+u)^9+(1+v)^9]+7y+\sum_i p_i X_i\ \ge T,
 \qquad F=\tfrac14[(1+a)^9+(1-a)^9].
\]
It applies throughout the closed correlation interval, both signs of all admissible antipodal data, \(u,v\in[-1,1]\), arbitrary real \(L,j_E,j_O\), and the two nonnegative \(b\)'s satisfying the conditional upper bounds below. The proof does not impose monotonicity or compression. Failure to certify a table returns False. Malformed inputs raise an exception. The function audit(t,T,splits=3) returns the number of accepted spatial leaves, maximum spatial depth, and number of accepted correlation subintervals. An inconclusive branch raises Unresolved. Passing splits=0 prohibits correlation subdivision.

For balanced signs, \(D=256\Delta_9=F-\mathbb E(1+h)^9/2\). If the spectral checker supplies an upper bound \(U\) on \(\sum_i p_i\mathbb E X_i\), taking expectations yields \(D\ge T-U\). When using the unrestricted multiplier of row 32, that spectral bound requires stationarity. In fact
\[
 Y_{32}-\mathbb E X_{32}=\tfrac29 a(1-a^2)D'(a).
\]
Here \(Y_{32}=a(1-a^2)[(1+a)^8-(1-a)^8]/2\) and \(X_{32}\) averages \((1+h)^8[(1-a^2)h+j]\) over the two endpoints. The factor \(2/9\) follows from \(s h+j=s\mathcal Lh=as\,\partial_a h\), with \(s=1-a^2\) and \(\mathcal L\) the degree operator. A collection of such tables rules out a low interior stationary value on its covered region. Any argument treating endpoint minima, or extending the result through uncovered correlation intervals, must supply the corresponding bounds separately.

## Expansion before taking controls

Use \(r=a^2,\ s=1-r,\ y=(u+v)/2,\ z=(u-v)/2\). The sign pair has even part \(e\in\{-1,0,1\}\) and odd part \(o=1-e^2\) after orientation. Reversing antipodes negates \(o,L,z,j_O\), exchanges \(u,v\) and their \(b\)'s, and leaves \(P\) unchanged. Both orders of the two spatial blocks are needed when \(e=0\). For \(e=\pm1\), \(o=0\), so exchanging blocks again preserves the chosen orientation and only one order is needed.

Write \(W=w_h,\ U_0=3w_l-2m_h^2,\ K=a\sqrt{W/s}\). For each cut \(c\), put \(\eta_c=1\) for \(c\ge0\) and \(-1\) otherwise, \(d_c(h)=(\eta_c(h-c))_+\), and denote its multiplier by \(p_c^*\). Define
\[
 C_*(h)=\sum_c p_c^*\,\eta_c\,d_c(h)^2/(1-|c|)^2.
\]
Thus \(C_*'(h)=2\sum_c p_c^*d_c(h)/(1-|c|)^2\). Split spatial intervals at zero and all cuts with a nonzero multiplier at either endpoint. On each closed piece the following are single polynomials in \(h\).
\[
\begin{aligned}
 J(h)&=\tfrac12[p_{14}h^2+p_{37}h^3+p_{32}(1+h)^8+C_*(h)],\\
 C(h)&=-\tfrac14(1+h)^9+\tfrac12(7+p_1)h+\tfrac14(p_4+p_5)h^2
 +\tfrac12 p_{13}(1-h^2)\\
 &\quad +r p_{14}h+\tfrac12s p_{14}h^3+\tfrac12s p_{37}h^4
 +\tfrac12s h[p_{32}(1+h)^8+C_*(h)],\\
 Z(h)&=p_{13}+2r p_{14}h+3r p_{37}h^2+r C_*'(h),\\
 N(h,H)&=K[p_{24}(1+h)+s p_{36}(1+H)] .
\end{aligned}
\]
The letter \(H\) in \(N\) denotes the opposite spatial endpoint. In particular the \(p_{36}\) term uses that opposite endpoint. Substituting the conditional residual \(1-h^2-b^2\) in rows 13, 14 and 37 gives exactly these expressions. The terms in \(p_{37}h^2\) cancel outside \(Z\).

The resulting expression for \(P\) is
\[
 \sum_{i=0}^4 f_i L^i+p_{20}j_E^2+p_{21}j_O^2+E(L)j_E+O(L)j_O
 -\tfrac12[Z(u)b_1^2+N(u,v)b_1+Z(v)b_2^2+N(v,u)b_2],
\]
where \(t_{38}=1/5,\ t_{39}=2/5\) and
\[
\begin{aligned}
 f_4 &=p_{35}-as p_{34}-sr^2p_{37}
       +\sum_{i=38,39}(2t_i-3t_i^2U_0)p_i,\\
 f_3 &=p_{34}(z-a^3o)-2o\sum_{i=38,39}t_i p_i,\\
 f_2 &=p_{15}-r p_{19}e+p_{30}e^2+(p_{19}-s p_{33})y,\\
 f_1 &=p_{16}o+p_{17}z+p_{24}(u^2-v^2)/4,\\
 f_0 &=F+p_0+p_2e+p_8 e^2+(p_4-p_5)uv/2+p_6ey+p_7oz+C(u)+C(v),\\
 E(L)&=p_3+p_{11}e+p_9y+J(u)+J(v)-p_{36}zL+p_{33}L^2,\\
 O(L)&=p_{12}o+p_{10}z+J(u)-J(v)+(p_{18}+p_{36}y)L .
\end{aligned}
\]
No truncation of \(L,j_E,j_O\) is used.

## Chords in correlation and conditional bounds

Every use of \(K\) in the displayed expression is inside \(N\). Because \(p_{24},p_{36},b_i\ge0\), replacing \(K\) by an upper bound decreases the objective. The second derivative is \(3a\sqrt W/(1-a^2)^{5/2}\ge0\). Use the chord of upper endpoint values of \(K\), rounded upward with an integer square root. The product with \(s p_{36}\) is formed **after** taking the chord of \(K\). A chord of \(sK\) would need a different justification.

The conditional estimates used here are those for equally biased Fourier coefficients and conditional entropy in the preceding order-seven argument, together with the complementary upper-side estimate in Cap.md. With \(t=|h|,\ x=1-t\), they give the following separate upper bounds on \(b^2\).
\[
\begin{aligned}
 B_0&=1-t^2,\\
 B_1&=1-t^2-\frac{1-a}{1+a}(1+t)(a-t),\\
 B_2&=\frac{4a}{(1-a^2)\log((1+a)/(1-a))}\,x^2\log(2/x),\\
 B_3&=1-t^2-\frac{a+3/4}{1-a}(1-t)(t-a) \quad (a\ge2/5).
\end{aligned}
\]
Outside the active side of either biased estimate the formula exceeds \(B_0\), so the positive parts may be dropped without splitting at \(t=a\). \(B_3\) is enabled only if the entire correlation block starts at or above \(2/5\). The value at \(x=0\) is taken by continuity.

Each candidate admits a polynomial upper bound of degree at most two in \(h\) and one in \(a\). The sign of \(h\) is fixed on each block. At fixed \(t\), the second derivatives in \(a\) of the two biased candidates are \(4(1+t)^2/(1+a)^3\) and \((7/2)(1-t)^2/(1-a)^3\). Thus upper chords are safe. The factor multiplying \(x^2\log(2/x)\) in \(B_2\) is \(2/R(a)\), with
\[
 R(a)=(1-a^2)\operatorname{atanh}(a)/a
     =1-\sum_{k\ge1}\frac{2a^{2k}}{(2k-1)(2k+1)}.
\]
Here \(R\) is positive and concave on \((0,1)\), hence \(2/R\) is convex. For \(x_0\) the midpoint of the \(x\) interval, concavity of \(x\log(2/x)\) gives
\[
 x^2\log(2/x)\le x x_0+x^2(\log(2/x_0)-1).
\]
This nonnegative bound can be multiplied by the chord of the upper endpoint estimates of \(2/R\).

To enclose each logarithm, divide by a power of two so the remaining argument \(z\) lies in \([1,2]\). With \(v=(z-1)/(z+1)\le1/3\), sum \(2\sum v^i/i\) over odd \(i\le35\). For the reduced argument the remaining series is bounded by \(4v^{37}\). Directed integer operations at scale \(10^{21}\) enclose the powers and partial sums. The independent rational interval for \(\log 2\) uses the geometric remainder \(2v^{37}/(37(1-v^2))\). The lower logarithm is used in the denominator and the upper logarithm in the tangent. Finally round each quadratic Bernstein control upward, which preserves the upper bound even if a control is negative.

## Eliminating \(b_1,b_2\) before the final tensor test

Let \(B_{i,n}\) denote the normalized Bernstein basis. In this section first hold the opposite coordinate \(H\) fixed at one of the two ends of its current block. After replacing \(K\) by the upper chord, \(Z(h)\) and \(N(h,H)\) are polynomials of bidegrees at most \((3,2)\) and \((4,1)\) in \((a,h)\). Compute their exact controls in degree \((7,7)\) by direct elevation. For each index \((k,i)\), round the two controls upward to \(z,n\) in units of \(S^{-1}\) with \(S=10^{13}\). The two terms in \(N\) may be rounded separately since \(1+H\ge0\). The upward direction is valid because \(b\ge0\). The upper estimates can now be used term by term with nonnegative Bernstein weights.

For this index choose **one** available cap polynomial \(B\) on the full block, and any \(q>0\) with \(\mu=z+q\ge0\). In actual units,
\[
 z b^2+n b=(z+q)b^2-q b^2+n b
            \le \mu B(a,h)+\frac{n^2}{4q}.
\]
The score and integer square root in make_budget and budget only select the cap and a near-optimal \(q\). The proof relies solely on the verified signs. More precisely, if \(Z,N,Q\) are the scaled integers for \(z,n,q\), the choice
\[
 Q=\max\{-Z,\ 1+\lfloor\sqrt{N^2 S/f}\rfloor\},\qquad f\ge4
\]
ensures \(Q>0,\ Z+Q\ge0\), even at a saturated endpoint or when \(N=0\). Rounding \(N^2/(4Q)\) upward in scaled units is safe.

Multiply each resulting degree \((1,2)\) polynomial by its degree \((7,7)\) basis weight. The identity
\[
 B_{i,n}B_{j,m}=\frac{\binom ni\binom mj}{\binom{n+m}{i+j}}B_{i+j,n+m}
\]
gives the final degree \((8,9)\) controls by summing the contributions. This explains the weights in budget. It is essential that the choice of cap and \(q\) takes place **before** this product. Taking a minimum separately between final control arrays would not follow from pointwise upper bounds.

Repeat for the other endpoint of \(H\). For each fixed \(a,h,b\), the expression being bounded is affine in \(H\), so its upper bounds at the two endpoints may be interpolated. In degree nine, the control with index \(j\) is the weighted mean with weights \((9-j)/9,j/9\). When row 36 vanishes the bound is independent of \(H\). Doing this on both sides of the tensor and including the factor \(1/2\) gives the denominator 18 in test. Round the combined cost upward and subtract it.

## Exact controls and the error allowance

There is no reverse degree conversion in the verifier. The function bern forms each product of affine factors at its natural degree, then elevates by the missing factors \(1=(1-x)+x\) in the local correlation coordinate. It rejects input degree above the requested degree. The largest ordinary correlation degrees are eight in \(F\) and seven in \(sr^2p_{37}\). The two degree-nine terms of the benchmark cancel exactly. The checker uses
\[
 F=\frac12\sum_{m=0,2,4,6,8}\binom9m a^m.
\]
The cost polynomial was separately built in bidegree \((8,9)\) in \((a,h)\). All remaining ordinary terms are evaluated at correlation degree eight and spatial degree nine in both variables. There is no polynomial approximation of \((1+h)^9\).

For a spatial interval \([l/q,h/q]\), the degree \(n\) control of the monomial \(x^j\) at index \(i\) is
\[
 \frac{\sum_k \binom ik\binom{n-i}{j-k}h^k l^{j-k}}{\binom nj q^j}.
\]
This polarization formula accounts for powers. Every active cut lies on a block boundary, with a consistent polynomial value on both sides. In time_controls the denominator \(d\) is the least common multiple of all rational coefficient denominators multiplied by \(4\cdot10^6\). Thus all divisions by 2, 4, \(10^3\), \(2\cdot10^6\) used in poly and raw before converting to scale \(S\) are exact. The cross-term \(uv\) uses the product of the two exact linear controls. Its denominator includes \(2\cdot9^2=162\) with the factor \(1/2\) in \(f_0\). It is legitimate because the variables belong to different axes.

The final rounding permits a small uniform loss without bounding \(L\). Put \(\epsilon=1/S\). First include the certified cost bound in the constant and subtract the threshold. Floors of ordinary constant contributions and upward rounding of the threshold and cost only lower the result, except for the explicitly signed \(e\) and odd-side contributions. Their possible gain is at most \(4\epsilon\). For degrees one through four in \(L\), each pre-elimination coefficient has at most one rounded common term and two rounded side terms. Its error is at most \(3\epsilon\), even after sign changes. Hence the total possible gain in the ordinary part is bounded by \(20\epsilon(1+L^4)\), using \(|L|^i\le1+L^4\) for \(0\le i\le4\).

Each of the three coefficients of \(E(L)\) and the two coefficients of \(O(L)\) has error at most \(3\epsilon\). The respective positive quadratic controls are replaced by
\[
 \tilde p=(\lfloor S p\rfloor-1)/S>0.
\]
The reserved amount \(p-\tilde p\ge\epsilon\) absorbs the rounding error of the corresponding linear coefficient. Indeed if the error in \(E(L)\) is \(\delta(L)\), the original quadratic exceeds the rounded one by at least
\[
 -\frac{\delta(L)^2}{4\epsilon}
 \ \ge\ -\tfrac94\epsilon(1+|L|+L^2)^2
 \ \ge\ -\tfrac{81}4\epsilon(1+L^4).
\]
The same estimate holds for \(O\). The deductions of \(200\epsilon\) from the constant and \(200\epsilon\) from the leading coefficient cover both losses and the ordinary rounding. No subsequent coefficient is rounded.

## Quartic check and subdivisions

For each tensor control of degrees \((8,9,9)\) of the rounded polynomial, minimize the two unrestricted quadratic variables by subtracting \(\tilde E(L)^2/(4\tilde p_{20})+\tilde O(L)^2/(4\tilde p_{21})\). In integer units multiply by \(4P_eP_o\) with \(P_e=S\tilde p_{20},P_o=S\tilde p_{21}\). The square in the even variable is then multiplied by \(P_o\), the odd square by \(P_e\). All products use unbounded integers. This leaves the real quartic
\[
 P_4(x)=Ax^4+Bx^3+Cx^2+Dx+E,\qquad x=L .
\]
Reject this control if \(A\le0\) or \(E<0\). The fast acceptance check uses
\[
 P_4=A(x^2+Bx/(2A))^2+(C-B^2/(4A))x^2+Dx+E.
\]
If \(t=4AC-B^2\ge0\) and \(tE\ge AD^2\), both parts are nonnegative, including the case \(t=0\).

Otherwise compute the Sturm chain \(P_4,P_4',Ux^2+Vx+W,Hx+J,K_0\) with
\[
\begin{aligned}
 U&=3B^2-8AC,\quad V=2BC-12AD,\quad W=BD-16AE,\\
 H&=4A(UW-V^2)+3BUV-2CU^2,\quad J=3BUW-4AVW-DU^2,\\
 K_0&=VHJ-UJ^2-WH^2 .
\end{aligned}
\]
The last three entries are the negatives of the successive remainders scaled by \(16A,U^2,H^2\). If \(U,H,K_0\) are nonzero, the sign variations at the two infinities sum to four since the degrees decrease by one each time. The test requires exactly two variations at positive infinity, proving absence of real zeros. The positive leading coefficient now gives strict positivity. A degenerate or inconclusive chain never certifies a control.

All \(9\cdot10\cdot10=900\) controls must pass on every accepted spatial leaf, so the nonnegative tensor basis proves the polynomial bound throughout the block. A failed test bisects one spatial axis and rechecks both children. Spatial depth 26 triggers a correlation retry on the whole interval. Such a retry bisects correlation and averages the two multiplier vectors **exactly**, so both restrictions represent the given affine function. Failure to close all subintervals within the allowed depth does not certify a table.

## Reproduction

From the project root, with Python 3.12 and the standard library, run

~~~powershell
$py = (Get-Content -LiteralPath .\py.txt | Select-Object -First 1).Trim()
& $py -B .\center\SpatialTests.py
~~~

For a single table with a supplied spatial threshold, run

~~~powershell
& $py -B .\center\Spatial.py .\center\Sample1.json 1/100 0
~~~

The final argument limits correlation bisections. The helper files Sample1.json through Sample3.json use integer multiplier vectors obtained by rounding the trial records of lead/run to the nearest multiple of \(10^{-9}\), with the same vector at both endpoints. The input coordinates for the three source records were \((.28,0,.6,0,.75,1)\), \((.68,0,.6,0,.52,1)\), \((.95,0,.5,.665,.715,1)\), in the order of the argument list in solve. The JSON tables alone suffice for the runs.

| Table | \(a\) | \(m\) | \(w\) | Spatial \(T\) | Leaves | Depth |
|---|---|---|---|---:|---:|---:|
| Sample1 | [.28,.2801] | [0,.6] | [0,.75] | .01 | 1494 | 8 |
| Sample2 | [.68,.6801] | [0,.6] | [0,.52] | .01 | 1454 | 4 |
| Sample3 | [.95,.9501] | [0,.5] | [.665,.715] | .01 | 77 | 11 |

Each table passed without correlation bisection. These sample tests establish the **spatial** inequality only. A bound on \(D\) further requires an independently verified spectral upper bound and the premise for row 32.

The regression suite compares original rows against the expanded polynomial at 94 exact rational inputs, including nonconstant multipliers and positive, negative, and zero cuts. It independently evaluates the \(b\) budgets at 432 rational combinations, including blocks crossing \(a=.4\) and reaching \(a=.9999\). A synthetic table exercises the entire interval \([.19,.9999]\) with \(m_h=.72\), \(w_l=0\) and a deliberately large constant. It tests the input domain only. The tests also cover singleton intervals, polarization, wrong multiplier signs, an impossible threshold, and quartic smoke cases. The continuum proof is the Bernstein and Sturm argument above.

