# A common linear separator on a nontrivial parameter band

Use the notation of [Oct](Oct.md). Assume $0<a<1$, $r=a^2$, $\sigma=1-r$, $l\le w\le h$ and $m\le M$. Define
$$
 t=3(l+h)-4M^2,\qquad C=2h^2[3(h-l)+4M^2]^2,\qquad
 V_t=\mathbb E\left[L^4\frac{y/r-re}{\sigma}-t L^2 e\right].
$$
For every real multiplier $q$ one has
$$
 2qV_t\ \le\ \mu_2+q^2 C .
$$
Indeed $V_t=\langle g_2,\Pi_2(L^4-tL^2)\rangle$ as in Oct. The $ij$ coefficient of the second factor is
$$
 2c_i c_j [6w-t-4(c_i^2+c_j^2)] .
$$
The bracket lies in $[-3(h-l)-4M^2,3(h-l)+4M^2]$. Since $\sum_{i<j}4c_i^2 c_j^2\le 2w^2$, the squared norm is bounded by $C$. Complete a square against $g_2$. Neither the band nor the multiplier requires knowing any fourth or higher power sum of the coefficients.

With $l=.61$, $h=.665$, $M=.30$, $q=-1/2$ the same linear inequality excludes both Oct witnesses at $a=.65$. Its violation exceeds $.00769$ on Oct128 and $.00880$ on Oct244.

Run python -B band.py in this directory to verify the two rational comparisons. The program uses oct.py and both JSON files. Run the checks in Oct separately for their complete constraint lists.
