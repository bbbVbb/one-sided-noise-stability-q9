# A complementary biased first-level estimate

Let $Y_i$ be independent signs with common absolute bias $a\in[2/5,1)$, $g$ any sign and $h=\mathbb E g$. Write $t=|h|,\ \sigma=1-a^2,\ Z_i=(Y_i-a)/\sqrt\sigma$ after reflections to positive bias; also flip the output to have $h=t$. Set $L=\sum c_i Z_i$, $c_i=\mathbb E g Z_i$, $B=\mathbb E L^2$ and $H=1-t^2-B$. For $a\le t\le1$, we claim
$$
 H\ge (a+3/4)(1-t)(t-a)/(1-a).
$$
This controls the side not treated by the positive term of §5 in the order-seven paper. It applies conditionally at every vertex of a Boolean noise problem. It does not require balance or monotonicity.

Take $a<t<1$ and $B>0$, as the other cases follow by direct substitution (use $a+3/4<1+t$). Write $s_i=|c_i|/\sqrt\sigma$, $z=(t-a)/(1-a)$ and $C=a+3/4$. From the two conditional means in $[-1,1]$ we have $s_i\le 1-z$. By the Boolean derivative argument (2) in the biased lemma, $H\ge\sigma s_i(1-s_i)$. If $H<C(1-t)z$ then
$$
 s_i<\lambda=\frac{1-\sqrt{1-4Cz(1-z)/(1+a)}}2.
$$
Indeed the forbidden closed interval between the two roots contains $1-z$ in its interior, since $C<1+a$.

Use the two distinct consequences of the sign restriction. First, by Cauchy-Schwarz with the weight $1-g$,
$$
 B^2=(\mathbb E(1-g)L)^2\le(1-t)(B-\mathbb E gL^2).
$$
Second, in the expansion $g=t+L+R$ the projection of $L^2$ onto degrees at least two is $2\sum_{i<j}c_i c_j Z_i Z_j$ of norm at most $\sqrt{2}B$. Since $\mathbb E Z_i^3=-2a/\sqrt{\sigma}$,
$$
 \mathbb E gL^2\ge tB-2a\lambda B-\sqrt{2H}B.
$$
Combining yields $2t\le 2a\lambda+H/(1-t)+\sqrt{2H}$. This contradicts the following scalar inequality on $2/5\le a\le1$, $0\le z\le1$:
$$
 2(a+(1-a)z)-a(1-\sqrt{1-4Cz(1-z)/(1+a)})-Cz-\sqrt{2C(1-a)z(1-z)}>0.
$$
Run Cap.py with Python assertions on. For each rectangle $[l,h]\times[u,v]$ the first term is minimized at $(l,u)$, the three subtractions are bounded by using $a=h$ and $C=h+3/4$ except for $1-a\le1-l$, and $z(1-z)$ is maximized by clamping $1/2$ to $[u,v]$. The root bounds use integer square roots directed at scale $10^{10}$. All 1927 leaves pass. The required monotonicity in the first root follows from $C/(1+a)=1-1/(4(1+a))$.

For $t<a$ use the other side $H\ge(1-a)(1+t)(a-t)/(1+a)$ proved in §5. To implement the new side on a whole segment without splitting at $t=a$, take its minimum cap with $1-t^2$. The cap $1-t^2-C(1-t)(t-a)/(1-a)$ is a convex function of $a$ at fixed $t\in[0,1]$, since it equals $1-t^2-(a+3/4)(1-t)+(a+3/4)(1-t)^2/(1-a)$. Thus an upper chord in the correlation parameter is safe.
