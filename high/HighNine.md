# A ninth-moment bound above correlation 0.99

Let \(g\) be a balanced sign on a finite uniform sign cube, \(h=T_a g\), \(w_n=\|g_n\|_2^2\) the masses of its homogeneous Walsh projections, \(c_i=\widehat g(\{i\})\), \(w=w_1,\ m=\max_i |c_i|\). Put \(r=a^2,\ s=1-r,\ p=(1-a)/2\) and
\[
 \Delta_9=\frac{p^9+(1-p)^9}{2}-\mathbb E\left(\frac{1+h}{2}\right)^9.
\]

**Theorem.** For \(m\le .72,\ .99\le a\le1\) we have
\[
 512\Delta_9=1+36r+126r^2+84r^3+9r^4-\mathbb E(1+h)^9\ge .1s .
\]
Equivalently, in the quarter-sum normalization \(D_9=256\Delta_9\ge .05s\). Equality holds at \(a=1\). Below, assume \(a<1\). No stationarity or monotonicity assumption is made. All terminating decimals are rational. The proof adapts the edge and hinge estimates of HighEight and introduces a weighted fourth-level restriction.

## 1. A first-level estimate

We recall the elementary proof from Level.md that \(m\le .72\) implies \(w\le .75\), even without balance. Write \(L=\sum c_i X_i\). For \(0<q\le\pi/2\),
\[
 \cos t\ge\cos q+\frac{\sin q}{2q}(q^2-t^2).
\]
On \([0,\pi]\) the difference has minimum at \(q\) by monotonicity of \(\sin t/t\). Above \(\pi\) its derivative is positive, and evenness suffices. If \(m\le .5\), use \(t=\pi(L-g),\ q=\pi/2\) and \(\mathbb E\cos t=-\prod_i\cos(\pi c_i)\le0\). Since \(\mathbb E(L-g)^2=1-w\), this proves the claim.

For \(m>.5\) arrange \(c_1=m\), set \(g=u+X_1v,\ A=L-mX_1,\ V=w-m^2\). Here \(u,v\in\{-1,0,1\}\) depend on the other signs, \(|u|+|v|=1,\ \mathbb E v=m\). Then \(\mathbb E u^2\le1-m,\ |c_i|\le1-m\) for \(i>1\), and \(\mathbb E uA=V\). If \(w>.75\), we get \(\mathbb E(A-u)^2< (m-.5)^2\). Apply the last inequality for cosine with \(t=2\pi(A-u), q=2\pi(m-.5)\). It gives \(\prod_{i>1}\cos(2\pi c_i)>\cos q>0\). A negative factor would require at least two negative factors, each of magnitude at most \(\cos q\). If there are none, the product is at most \(e^{-2\pi^2V}<1/10<\cos q\) since \(V>3/16\) and \(\cos q\ge\sin(.06\pi)\ge.12\). This proves the first-level estimate.

## 2. The weighted spectral restriction

Put \(e=(g(X)+g(-X))/2,\ o=g-e,\ D_{\rm ev}=\mathbb E e^2=\sum_{n\ {\rm even}}w_n\). Set \(b_4=.76\). In the following table the claim is
\[
 2w+w_2-b_4w_4\le 2-z. \tag{1}
\]
The last column specifies the edge correction used later.

| lower \(m_0\) | upper \(M\) | \(z\) | cut threshold |
|---:|---:|---:|---:|
|0|.11|.632|.60|
|.11|.16|.618|.70|
|.16|.20|.595|.75|
|.20|.24|.573|.75|
|.24|.28|.549|.80|
|.28|.31|.529|.80|
|.31|.35|.503|.80|
|.35|.40|.490|.80|
|.40|.50|.480|.80|
|.50|.72|.4516|.80|

For the final row write \(g=u+X_1v\) as in Section 1. The two slices \(u\pm v\) are signs of means \(\pm m\) by balance. Each singleton coefficient has magnitude at most \(1-m\) by subtracting the sign of its mean. For each slice \(f\), use an independent sign \(T\) to form \(Tf(TX)\). Its singleton coefficients are the mean and singleton coefficients of \(f\). Averaging the first-level estimate gives \(m^2+w_1(u)+w_1(v)\le .75\). Since \(w_1(u)+w_2(u)\le1-m\), we get
\[
 2w+w_2=2m^2+2w_1(u)+w_2(u)+w_1(v)
       \le1.75-m(1-m)\le1.5484.
\]
For \(m\le .50\), we have
\[
 2w+D_{\rm ev}\le \mathbb E\{\max(1,4|L|)-2L^2\}\le1.52 .
\]
The first step uses \(\mathbb E oL=w\) and the dichotomy \(o^2+e^2=1\). For the second, majorize the integrand by \(1.52-.52\cos(3.1415 L)\). Its expectation is at most 1.52 by independence. The constant branch is immediate. On \(0\le L\le3\) the verifier checks the other branch with the degree-40 Taylor upper bound for cosine, valid by repeated integration of \(1-\cos t\ge0\). The remaining range follows by symmetry and \(4x-2x^2\le-6\) for \(x\ge3\).

### Controlling the second and fourth levels together

Let \(R\) and \(D\) denote the raising and lowering parts of multiplication by \(L\). On \(\chi_S\), \(R\) adds one index outside \(S\) with weight \(c_i\) and \(D\) removes one index in \(S\) with weight \(c_i\). They are adjoint and
\[
 (DR-RD)\chi_S=\big(w-2\sum_{i\in S}c_i^2\big)\chi_S.
\]
It follows that \(\|L g_2\|_2^2=\|Rg_2\|_2^2+\|Dg_2\|_2^2\ge(w-4M^2)w_2\). Also \(\|Dg_4\|_2^2\le4w w_4\), by Cauchy-Schwarz at each output triple and counting the four triples of a quadruple. The projection of \(Le\) onto levels 1 and 3 is \(Lg_2+Dg_4\), since \(g_0=0\). Thus if \(w\ge w_0\ge4M^2\),
\[
 \mathbb E e^2L^2\ge
  \big(\sqrt{(w-4M^2)w_2}-2\sqrt{w w_4}\big)_+^2. \tag{2}
\]
For \(0\le\beta\le1,\ \tau\ge0\), take either \(\beta=1\) or
\[
 w_0\ge4M^2,\qquad
 \tau(\beta+b_4)(w_0-4M^2)\ge(1-\beta)(\beta+b_4+4\tau w_0).
\]
In the second case the same inequality holds at \(w\ge w_0\) because \((w-4M^2)/(\beta+b_4+4\tau w)\) is increasing. Minimizing the right side of (2) times \(\tau\) plus \((\beta+b_4)w_4\) over \(\sqrt{w_4}\ge0\) gives at least \((1-\beta)w_2\). Consequently for every \(A>0\),
\[
\begin{aligned}
 2w+w_2-b_4w_4
 &\le 2w+\beta D_{\rm ev}+\tau\mathbb E e^2L^2\\
 &\le\mathbb E\{\max(\beta+\tau L^2,A|L|)-(A-2)L^2\}.
\end{aligned}\tag{3}
\]

### Trigonometric certificates for (3)

The file trig.json gives ten rows. A row has the entries \(100M,100w_0,100w_1,1000z\), the vector \((A,\delta,\alpha,\beta,\tau)\) scaled by \(10^7\), then triples \((j,10^7c_j',1000g_j)\). Here \(w_1\) in the row format is the upper endpoint of the weight range, unrelated to the notation for the Walsh mass. These rows for \(m\le M,\ w_0\le w\le w_1\) imply
\[
 \max(\beta+\tau x^2,A|x|)-(A-2)x^2
       \le\alpha+\delta x^2+\sum_j c_j'\cos(jx). \tag{4}
\]
The verifier proves both branches on \([0,3.2]\). Above \(\pi\), fold \(x\) to \(x'=\arccos(\cos x)\). Every cosine is unchanged, and \(x+x'\ge 2\pi\). The two gaps between the right and left sides cannot decrease on passing from \(x'\) to \(x\) because \(A+\delta-2\ge\tau\) and \(6(A+\delta-2)\ge A\). Evenness treats the negative axis.

The grid spacing is .001. At each grid point the program approximates cosine by its degree-40 Taylor sum rounded down in units of \(10^{-24}\). The initial error is below two units since \(3.2^{42}/42!<10^{-24}\) and the degree-42 partial sum is a lower bound. Compute subsequent cosines using \(C_{j+1}=2C_1 C_j-C_{j-1}\), rounding down each time. Since the approximate \(C_1\) has magnitude at most 1 and the true cosines do also, the errors in units satisfy \(E_{j+1}\le2E_j+E_{j-1}+5\), whence \(E_j\le5^j\). For each gap the bound on the absolute second derivative is \(2(A+\delta-2)+\sum_j j^2|c_j'|\). The error of interpolation by a chord is at most this bound times the squared grid spacing divided by eight. Both error allowances are included in the check of (4).

Now \(\mathbb E\cos(jL)=\prod_i\cos(jc_i)\). If \(c_j'<0\) and \(jM\le1.57\), the verifier proves \(\cos(jM)\ge e^{-g_jM^2}\). Then \(\cos(jt)\ge e^{-g_jt^2}\) for \(|t|\le M\) since \(-\log(\cos v)/v^2\) increases on \((0,\pi/2)\). This follows by integrating \(\tan v\) and using the increase of \(\tan v/v\). In this case the expected contribution is at most \(c_j'e^{-g_jw}\). Otherwise use \(|\cos(jt)|\le e^{-g_jt^2}\). Up to \(|jt|=\pi/2\) this follows by \(g_j\le j^2/2\). Beyond this point use \(jM<3.14\) and the endpoint check \(\cos(jM)\ge-e^{-g_jM^2}\). In this case the bound on the contribution is \(|c_j'|e^{-g_jw}\). The endpoint checks use the order-30 cosine lower polynomial and positive exponential sums through degree 40 with a geometric tail.

The upper bound on the expected right side of (4) is checked against \(2-z\) on each weight interval of length \(1/5000\) using the larger endpoint value of every term separately. Powers of \(e^{-g_j/5000}\) are evaluated with directed multiplication at denominator \(10^{23}\), starting from the degree-14 upper or degree-15 lower Taylor bound. The elementary estimate \(2w+w_2\le1+w\) suffices when \(w\le .34\). Over \([.34,.75]\) the code checks coverage in cells of width .01 using either this elementary estimate or one of the trigonometric certificates. This proves (1).

## 3. A directional edge correction

Set \(D_i h(X)=(h(X)-h(X^{\oplus i}))/2\), \(\mathcal N=\sum_iD_i\), \(G=\sum_i(D_i h)^2,\ j=s(\mathcal N-1)h,\ H=1-h^2-sG/r\). We have \(0\le H\le1-h^2\). Indeed, conditionally on \(X\) a noise copy \(Y\) has orthonormal functions \(1,(Y_i-aX_i)/\sqrt s\). The corresponding coefficients of \(g(Y)\) are \(h,\sqrt s X_iD_i h/a\) by the Walsh expansion. Bessel's inequality suffices.

For \(f_t(x)=(x-t)_+^2,\ |t|<1\), define
\[
 {\cal R}(f)=\mathbb E\{G f'(h)-f(h)\mathcal Nh\}.
\]
Averaging the two ends of an edge with values \(x>y\) gives the contribution
\[
 \frac{(x-y)^2}4
 \left(\frac{f'(x)+f'(y)}2-\frac{f(x)-f(y)}{x-y}\right)
\]
with zero contribution for equal values. It is zero for a quadratic or affine function. For \(f_t\) it is \((x-y)(x-t)_+(t-y)_+/4\ge0\).

Let \(D_*=1-\mathbb E gh\). In a direction attaining \(m\), the fraction of edges with unequal \(g\) is at least \(m\) by taking the signed mean difference. On each such edge let \(u,v\) be the \(h\)-values at the positive and negative ends of \(g\). Its contribution for \(f_t\) is at least
\[
 \frac{1-t^2}{2}\left(1-\frac{(1-u)+(1+v)}2
       -\frac{1-u}{1-t}-\frac{1+v}{1+t}\right).
\]
For \(u\ge v\), use the product of the three numbers \((u-v)/2,(u-t)_+/(1-t),(t-v)_+/(1+t)\) in \([0,1]\). The product is bounded below by one minus the sum of the three deficits. For \(u<v\) the proposed bound is nonpositive. By balance,
\(\mathbb E[1-h\mid g=1]=\mathbb E[1+h\mid g=-1]=D_*\).
The averages of \(1-u,1+v\) on the crossing edges extended by zero to all other edges are therefore at most \(D_*\) each. Summing yields
\[
 {\cal R}(f_t)\ge(1-t^2)m/2-(3-t^2)D_*/2 . \tag{5}
\]

## 4. The pointwise certificate

Use the same ten rows of Section 2 for each of the correlation intervals \([.99,.992]\) and \([.992,1]\). Each row in band9900.json or band9920.json lists \(10^4a_-,10^4a_+,10^4z,100m_0,100t_0\), then the vector \(C,d,A,H_0,V,T,L,F,\lambda_t\) scaled by \(10^7\). In this section \(L\) denotes a numerical parameter, independent of the linear form in Sections 1 and 2. The cuts \(t\) in order are
\[
 -.95,-.85,.15,.25,.35,.45,.55,.65,.70,.75,.80,.85,.90,.95 .
\]
Define
\[
 \phi(x)=F(x^2-1)+\sum_t\lambda_t
  \left((x-t)_+^2-(1-t)^2(1+x)/2\right).
\]
The weights \(\lambda_t\) are nonnegative. When \(m_0>0\), put
\[
 P_0=m_0\sum_{|t|\le t_0}\lambda_t(1-t^2)/2,\qquad
 Q_0=\sum_{|t|\le t_0}\lambda_t(3-t^2)/2 .
\]
Otherwise \(P_0=Q_0=0\). Use (5) for the selected cuts and nonnegativity for the others, giving \({\cal R}(\phi)\ge P_0-Q_0D_*\).

The pointwise test is the following inequality on \(b=\pm1,\ -1\le x\le1,\ 0\le y\le1-x^2,\ v\in\mathbb R\).
\[
\begin{aligned}
0\le{}&256(1+b)-(1+x)^9+C(x^2-1)+d(1-bx)+A(x-b)+H_0y\\
 &+Vv(x-b)+Tv^2+(sx+v)\phi(x)-r(1-x^2-y)\phi'(x).
\end{aligned}\tag{6}
\]
Minimize the quadratic in \(v\), producing the term \(-[\phi(x)+V(x-b)]^2/(4T)\) since \(T>0\). On each interval between consecutive cuts, the remainder is polynomial in \(x\) and separately affine in \(r,y\). The program tests the four combinations of endpoints \(a_-^2,a_+^2\) and \(0,1-x^2\) for each sign \(b\).

Take \((b,x,y,v)=(g,h,H,j)\) in (6) and average. The last two terms have expectation \(-s{\cal R}(\phi)\). The operator \(\mathcal N\) multiplies degree \(n\) by \(n\), so
\[
 \mathbb E H=1-\sum_{n\ge1}w_n(r^n+nsr^{n-1}).
\]
Using Parseval throughout, with \(k=n-1,\ d_s=d+sQ_0,\ B=C-H_0-d_s\), gives
\[
 256-\mathbb E(1+h)^9\ge\sum_{n\ge1}w_n\Psi_n,\qquad
 \Psi_n=B(1-r^n)+(d_s+Vks)(a^n-r^n)
       +H_0nsr^{n-1}-Tk^2s^2r^n+sP_0. \tag{7}
\]

## 5. All Fourier degrees

Let \(R_0=576.1,\ c=427\) and
\[
 Z_n=\min(n-1,2)+.76[n=4],\qquad
 L_n=L+Z_n(R_0-cs-L)/z.
\]
We check \(\Psi_n/s\ge L_n\). By (1), \(\sum_n w_n Z_n\ge z\), and \(R_0-cs>L\) on each row. The reference loss from 256 is
\[
 s(576-432s+120s^2-9s^3)\le s(576-427s)
\]
for the range of \(s\) in use. Thus the tests prove the theorem by (7).

For \(1\le n\le4\) it suffices to test a polynomial in \(a\) on the row interval. Multiply \(\Psi_n/s-L_n\) by \(1+a\) and use \((1-r^n)/s=\sum_{i=0}^{n-1}a^{2i}\), \((1+a)(a^n-r^n)/s=a^n\sum_{i=0}^{n-1}a^i\).

For \(n\ge5\), set \(x=-n\log r,\ t=ns\le x,\ S=1-a_-^2,\ L_n=U-Ws\), so \(U=L+2(R_0-L)/z,\ W=2c/z\). The verifier checks \(B>0\) and positivity of \(d,H_0,V,T\). For \(x\le .15\), use \(1-r^n\ge t r^{n-1},\ r^n\ge1-t\) and \(a^n(1-a^n)\ge n(1-a)a^{2n-1}\ge t(1-t)/2\). This gives
\[
 \Psi_n/s\ge n[(C-d_s/2)(1-t)-Tt]+P_0
    \ge5[(C-(d+S Q_0)/2)\cdot .85-.15T]+P_0>U .
\]
The last comparisons, including positivity of the bracket, are rational checks.

If \(x\ge .15\) and \(s\le .04\), then
\[
 0\le u_-=(1-.51s)x-s\le ks\le u_+=(1-s/2)x-s,
 \qquad ns/r\ge (1+s/2)x .
\]
For the lower bound on \(ks\) use \(-\log(1-s)\le s+s^2/2+s^3/[3(1-s)]\), whose product with \(1-.51s\) is at most \(s\) in this range. For the upper bound, average \(1/(1-v)\) on \([0,s]\) and apply Jensen to get \(-\log(1-s)\ge s/(1-s/2)\). For the last inequality use \((e^h-1)/h\ge1+h/2\) with \(h=-\log r\ge s\).

On any subinterval of \(s\) let \(q\) be its midpoint. Apply \(Ws^2\ge2Wqs-Wq^2\) in (7) to obtain
\[
\begin{aligned}
 e^x(\Psi_n-s L_n)\ge{}&
 [B+s(P_0-U+2Wq)-Wq^2]e^x-B\\
 &+(d_s+Vu_-)(e^{x/2}-1)+H_0(1+s/2)x-Tu_+^2 .
\end{aligned}
\]
The right side is concave in \(s\), so only the two endpoints of the subinterval are needed. The leading bracket is checked positive. At either endpoint replace both exponentials by their degree-24 Taylor lower polynomials and certify the resulting polynomial on \([.15,5]\) and \([5,\infty)\). If necessary, bisect the \(s\)-interval and use the new midpoints.

## 6. Reproduction

Run the following command in this directory, with the three JSON files and poly.py beside HighNine.py.

    python -B HighNine.py

Only standard-library integers and rational numbers are used. The univariate polynomial test on \([l,h]\) checks nonnegativity of all coefficients of \((1+t)^n p((l+ht)/(1+t))\) after clearing positive denominators. For \([l,\infty)\) it uses \(p(l+t/E)\) with \(E>0\) instead. Inconclusive bounded intervals may be bisected. Every terminal failure raises an exception. The log reports leaf counts for the spatial test, degrees 1 through 4, and the tail, in that order. The exploratory floating-point optimization programs are unnecessary for verification.
