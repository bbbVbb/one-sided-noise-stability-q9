# A low-maximum-coefficient obstruction with seven adjacent-level constraints

## Result and scope

At $a=13/20$ the files Counter.json and verify.py give a rational certificate with
$$
 m=\frac{1322176275}{8589934592}\approx .15392158,\qquad
 w=\frac{47227848412617819155}{73786976294838206464}\approx .64005670,\qquad
 256\Delta_9\le-.000791530 .
$$
It has 92 pairs of atoms, positive spectral masses in degrees 1 through 32, and real adjacent-level variables for degrees 2 through 17, set to zero at higher degrees. The result concerns sufficiency of a relaxation. It does **not** contradict the order-nine comparison for Boolean functions.

The tests include all of the following.

* The baseline rows 0 through 51 of the second-order model at the stated parameters, including the first-order stationarity identity and second-order inequality.
* The pointwise caps and both families of continuous hinges in both orientations, and the symmetric ninth and one-half order tests.
* The extra degree 3, 4 and 5 derivative identities of ../swap/Swap.md, and the additional orthogonalities of the two lifted variables against $L^4$ and against $L^3,L^5$.
* Exact second and fourth moments of the specified first-level vector, the pure cubic projection bound with its exact norm, and all eight scalar cubic tests from ../high/joint/Adjacent.md.
* The seven adjacent-level spatial equalities from that note with the simultaneous bounds on the same adjacent variables.

This differs from the earlier Swap test. Here the stronger moment checks of orders 6, 8 and 10 and the joint projection tests involving $L^4,L^5$ are **not** imposed. Section 4 gives a direct, uniform exclusion by one more linear inequality. In particular this certificate does not establish insufficiency of the union of all the tests in both directories.

## 1. The first coefficients are those of an actual balanced monotone function

Take the majority of 27 signs. Override its value by $+1$ whenever an independent group of eight signs is all positive and a further independent group of three signs contains at least one positive sign. Apply the reflected rule with value $-1$ when all eight signs are negative and the last three include a negative sign. This is monotone and odd, hence balanced. Each override has probability $7/2048$.

The first coefficients consist of 27 copies of
$$
 \frac{\binom{26}{13}}{2^{26}}\frac{1017}{1024},
$$
eight copies of $7/1024$ and three copies of $1/1024$. Indeed, the core influence is the majority pivotal probability times the probability of no override. On the remaining coordinates only the override contributes. For a sign in the final group its mean contribution on the positive event is $2^{-8}2^{-3}$, by subtracting the missing all-negative outcome, and the negative event contributes equally. All coefficients are nonnegative and the core value is largest. Summing their squares gives the displayed $w$. Only the coefficient vector and the indicated moments are transferred to the synthetic model. In particular the spectrum of the actual function, which is odd, is not prescribed.

## 2. Additional tests

Use $L=\sum c_iX_i$, $S_j=\sum c_i^j$ and $\mu_n=\|g_n\|_2^2$. The tests give $\mathbb E L^4=3w^2-2S_4$. Put $C=\mathbb E[gL^3]-\mathbb E[L^4]$. The degree-three part of $L^3$ has coefficients $6c_ic_jc_k$ at distinct triples, so its squared norm is
$$
 Q=36\sum_{i<j<k}c_i^2c_j^2c_k^2=6(w^3-3wS_4+2S_6).
$$
Bessel's inequality gives $C^2\le Q\mu_3$. This holds in the certificate with $\mu_3-C^2/Q>1.88\cdot10^{-7}$. Replacing $S_6$ in $Q$ by the upper bound $m^2 S_4$ and completing a square yields all scalar cubic tests. These are checked explicitly at the eight prescribed values as well.

For the adjacent-level test take $r=a^2$, $\sigma=1-r$ and $J=\sigma(\mathcal N-1)T_a g$. The input row $(u,v,e,L,j,k,b,c)$ represents $h=T_a g$ with values $u,v$ in the two orientations, $g=e\pm o$ with $o=1-e^2$, $J=j\pm k$, and linear form $\pm L$. Set $y=(u+v)/2$ and $z=(u-v)/2$. For each $n\ge1$ write $d$ and $\ell$ for the even and odd members of $n,n+1$, and define
$$
 T_i=a^i,\qquad J_i=\sigma(i-1)a^i,\qquad
 H_n=(T_d,T_\ell,J_d,J_\ell,T_dT_\ell,J_dT_\ell,T_dJ_\ell).
$$
The seven equalities and scalar inequalities checked are
$$
 \mathbb E[L(oy,ez,oj,ek,yz,zj,yk)-eL^2 H_1]
 =\sum_{n=2}^{17}H_n B_n,\qquad
 B_n^2\le(n+1)w\mu_n\mu_{n+1}.
$$
Here $B_1=\mathbb E[eL^2]$. For true functions multiplication by $L$ changes Walsh degree by one, which proves the identities with $B_n=\mathbb E[Lg_n g_{n+1}]$ and all degrees included. The degree-raising operator has squared norm at most $(n+1)w$ on degree $n$ by Cauchy–Schwarz on the $n+1$ choices of a removed coordinate. The finite choice in this file legally extends to higher degrees by zeros. This is a primal witness for the seven rows. There is no approximation of a spectral eigenvalue in the verification.

## 3. Exact reconstruction

In this directory use Python 3.10 or later with assertions enabled.

~~~text
python -B verify.py
~~~

The only input is Counter.json. The first routines follow the exact baseline implementation from ../second/Verify.py, with the new $a,m,w$. The first 92 variables are pair masses, followed by 32 spectral masses and 16 signed adjacent variables. The two orientations each carry half the pair mass. Spatial coordinates use scale $10^{12}$, fixed variables scale $10^{18}$. The 38 nulls are reconstructed by a rational square solve using the base equalities, probability normalization, three derivative identities, the fourth moment, and the seven adjacent identities. All equalities and positivity conditions are then rechecked.

As in ../swap/Swap.md the additional even and odd lifted variables are least-norm projections followed by independent zero-mean noises with the prescribed residual variances. This preserves the required inner products and the affine contribution to row 40. The hinge checks examine all breakpoints and all interior maxima of the piecewise quadratics. The verification uses rational arithmetic with one-sided elementary-function bounds. See verify.log for output. Search code is unnecessary to verify this result.

## 4. A uniform separating inequality

The sixth moment of every independent-sign linear form must satisfy
$$
 \mathbb E L^6=15w^3-30wS_4+16S_6
 \ \le\ 15w^3-\tfrac12(30w-16m^2)(3w^2-\mathbb E L^4).
$$
This follows by expansion, $S_6\le m^2 S_4$ and the fourth moment identity. At fixed $m,w$ the right side is affine in $\mathbb E L^4$. The certificate has $\mathbb E L^6>4.09568717$ whereas the upper bound is below $3.647944015$. The actual coefficient vector gives a sixth moment between $3.647944006$ and $3.647944007$. This rules out the spatial distribution even if one is free to choose another vector with the same $m,w$ and fourth moment.

There is also a consistency issue with the displayed adjacent variables beyond the seven rows. For genuine Boolean functions $\sum_n B_n=\mathbb E[Lg^2]/2=0$. The particular variables in this file sum to approximately $.1232153$ when $B_1$ is included. This observation concerns this choice of variables. Unlike the sixth moment separation it does not by itself exclude different adjacent variables with the same seven spatial expectations.
