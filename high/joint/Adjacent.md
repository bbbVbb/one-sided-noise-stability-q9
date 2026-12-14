# Seven adjacent-level rows for the ninth-moment stationary model

The base model is lead/heaven.py at order 9 with H=0 and no ts. In adjacent.py the parameters are appended in the following order.

* Rows 0 through 37 keep the original definitions.
* Rows 38 through 45 use the squared cubic estimate of the original 38 and 39, now at \(t=.2,.4,.6,.85,1,1.25,1.5,2\). Its proof is valid for all real \(t\), by completing a square.
* Rows 46 through 52 are the seven rows below with unrestricted multipliers.
* The normalized cuts follow from row 53 onwards.

Here the row index and Fourier degree are distinct. The spectral diagonal at positive degree \(n\) uses \(k=n-1\) in the original definitions. These notes use \(g_n\) for the Walsh projection at degree \(n\), \(\mu_n=\|g_n\|_2^2,\ L=g_1,\ w=\mu_1\le W\). Write \(e,o\) for the even and odd parts of the balanced sign \(g\), \(y,z\) for those of \(T_ag\), \(j_E,j_O\) for those of \(j=(1-a^2)(\mathcal N-1)T_a g\), where \(\mathcal N\) is the degree operator.

## Exact expectation identities

Define
\[
 B_n=\mathbb E[Lg_n g_{n+1}]\qquad(n\ge1).
\]
Multiplication by \(L\) changes degree by one in either direction. There is no contribution involving \(g_0\), by balance. For each pair \(n,n+1\) let \(d\) be the even degree in the pair and \(b\) the odd degree. Define \(T_i=a^i,\ J_i=(1-a^2)(i-1)a^i\), and
\[
 H_n=(T_d,T_b,J_d,J_b,T_dT_b,J_dT_b,T_dJ_b).
\]
For the vector of seven spatial rows put
\[
 X_*=L(oy,ez,oj_E,ej_O,yz,zj_E,yj_O)-eL^2 H_1 .
\]
The expectation of the first term is exactly \(\sum_{n\ge1}H_n B_n\), by expanding both factors by degree and retaining adjacent degrees. Moreover \(B_1=\mathbb E L^2 g_2=\mathbb E e L^2\), since \(L^2\) has degrees 0 and 2 only. Therefore
\[
 \mathbb E X_*=\sum_{n\ge2}H_n B_n .
\]
All spatial terms are invariant under replacing a cube point by its antipode. In particular the usual orientation \(o=1-e^2\) is admissible.

## Spectral upper bound

Let \(R\) denote the degree-raising part of multiplication by \(L\). Its coefficient at \(A\) on \(g_n\), for \(|A|=n+1\), equals
\(\sum_{i\in A} c_i\widehat g_n(A\setminus\{i\})\).
By Cauchy-Schwarz with \(n+1\) terms, followed by interchanging the finite sums,
\[
 \|R g_n\|_2^2
 \le(n+1)\sum_{|S|=n}\widehat g_n(S)^2\sum_{i\notin S}c_i^2
 \le(n+1)W\mu_n.
\]
Hence \(|B_n|\le\sqrt{(n+1)W\mu_n\mu_{n+1}}\).

Write \(D_n\) for the sum of the weighted original spectral rows, including all cubic rows, and \(q\) for the vector of the seven unrestricted multipliers. With \(\alpha_n=q\cdot H_n\), the new spectral upper bound is the supremum of the Rayleigh quotients on finitely supported real vectors of the symmetric tridiagonal matrix
\[
 M_{n,n}=D_n,\qquad M_{1,2}=0,\qquad
 M_{n,n+1}=\frac{\alpha_n}{2}\sqrt{(n+1)W}\quad(n\ge2).
\]
Indeed set the absolute value of the \(n\)th component to \(\sqrt{\mu_n}\). The vector has norm one by Parseval. Choose signs consecutively along the chain so that each cross term is nonnegative. This gives a quadratic form at least as large as \(\sum_n D_n\mu_n+\sum_{n\ge2}\alpha_n B_n\). This argument covers either sign of every multiplier. The sign choice only concerns this numerical comparison and imposes no conditions on \(g\).

## Changes to the spatial minimizer

Write \(q_1,\ldots,q_7\) in the displayed order. After gathering the coefficients of \(L j_E,L j_O,L^2,L\), the old spatial polynomial is updated by the increments
\[
 \Delta e_m=q_3 o+q_6 z,\qquad
 \Delta o_m=q_4 e+q_7 y,\qquad
 \Delta A=-e(q\cdot H_1),\qquad
 \Delta B=q_1oy+q_2ez+q_5 yz .
\]
The first two changes are made before completing the two squares in \(j_E,j_O\), the last two can be made afterwards. The coefficient of \(L^4\) remains unaffected by these seven rows. A spatial verifier must also account for the original \(L^3\) contribution from completing the square in \(j_E\), with the updated \(e_m\).

## Numerical scope

The file adjacent.py is an exploratory cutting-plane solver. It adds linear constraints from test vectors for the leading eigenvalues of the degree 1 to 140 truncation of \(M\). The spatial search uses a grid and local refinement. Neither of these numerical procedures proves a continuous inequality. The separate spectrum/adjacent.py verifier can handle all degrees. A complete certificate also needs a rigorous spatial bound, a coverage proof and justification of stationarity.

For the initial search at \(a=.8,\ m\le .6\), the recorded estimated spatial minimum minus the leading spectral eigenvalue was \(1.873420\) on \(0\le w\le .44\) and \(.581338\) on \(.44\le w\le .52\). The two files beginning with the tuple (0.8, 0, 0.6, ...) store the multipliers, estimated net margin, and cut list. A spatial comparison against a rigorous spectral upper bound must use the spatial minimum itself. The stored margin has already subtracted a numerical spectral estimate.
