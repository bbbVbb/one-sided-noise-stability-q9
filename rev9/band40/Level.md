# A density-sensitive bound at level one

Let $b:\{-1,1\}^n\to\{0,1\}$ have density $d\in[1/4,7/20]$ under the uniform law. Then
$$
 V=\|P_1 b\|_2^2\ \le\ \frac{3d}{8}+\frac1{32}.
$$
Here $P_1$ denotes orthogonal projection on singleton characters. Orient the coordinates to make $c_i=2\mathbb E bX_i$ nonnegative. Write $o=b(X)-b(-X)$ and $L=P_1o=\sum_i c_i X_i$. Orthogonality gives
$\mathbb E(o-L)^2=\mathbb E o^2-4V\le 2d-4V$.

Suppose the displayed conclusion fails. Put $y=2d-1/2$, $z=\pi^2 y/2$. Then $0<z<1$, $4V>1/2+3y/4$ and $\mathbb E(o-L)^2<y/4$. Since $o$ is integer-valued,
$$
 \prod_i\cos(2\pi c_i)=\mathbb E\cos(2\pi(L-o))
 \ge\cos\sqrt{2z}\ge1-z+z^2/6-z^3/90\ge1-z+.15z^2>0.
$$
The first inequality follows by supporting $\cos\sqrt s$ at $s=2z$. This function is convex for $0\le s\le\pi^2$ since $\sin r-r\cos r\ge0$ there with $r=\sqrt s$. Its tangent has negative slope and value at $\pi^2$ at most $-1$, so it remains a minorant after that interval. The next bound follows from alternating Taylor remainders.

Round each $c_i$ to the nearest multiple of $1/2$. Since $0\le c_i\le 2d\le.7$, the only possibilities are $0,1/2$. No ties are possible because the product is positive. The set $I$ of coefficients rounded to $1/2$ (i.e. those with $c_i>1/4$) has even size $k$, since their cosine factors are exactly the negative ones. With $S_k=\sum_{i\in I}X_i$, we have
$$
 T=\sum_i(c_i-\tfrac12\mathbf 1_{i\in I})^2
 =4V+k/4-2\mathbb E bS_k
 \ge4V+k/4-\mathbb E|S_k|
 \ge4V-\tfrac12>3y/4.
$$
Indeed $\mathbb E|S_2|=1$ and the increment from $k$ to $k+2$ is $\mathbb P(S_k=0)\le1/2$ for even $k\ge2$, with $k=0$ immediate. Thus by $\cos t\le e^{-t^2/2}$ for $|t|\le\pi/2$ applied to the rounded differences, the product is at most $e^{-2\pi^2 T}<e^{-3z}$. This contradicts
$$
 (1-z+.15z^2)(1+3z+4.5z^2)-1
 =z(2+1.65z-4.05z^2+.675z^3)
 \ge z(2-2.4z+.675z^3)>0,
$$
where the last parenthesis is decreasing on $[0,1]$ with value $.275$ at $1$.

