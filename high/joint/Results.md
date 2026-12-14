# Ninth moment at stationary points with first-level mass at most .52

Let \(g\) be a balanced sign, \(h=T_a g\), \(m=\max_i|\widehat g(\{i\})|,\ w=\sum_i\widehat g(\{i\})^2\), and
\[
 D_9(a)=256\Delta_9(a)=\frac{(1+a)^9+(1-a)^9}{4}-\frac12\mathbb E(1+h)^9 .
\]
The frozen tables certify
\[
 .68\le a\le.945,\quad 0\le m\le.6,\quad 0\le w\le.52,\quad
 D_9'(a)=0 \quad\Longrightarrow\quad D_9(a)\ge .001.
\]
Stationarity is for the original function with \(g\) fixed. This conditional result is used in the interior minimum argument. A complete global proof requires separate endpoint and remaining parameter estimates.

## Tables and comparison

Both directories use the extended seven-row convention in Adjacent.md with the eight cubic parameters \(t=.2,.4,.6,.85,1,1.25,1.5,2\). Table endpoints have units \(10^{-4}\), cuts have units \(10^{-3}\), and endpoint multipliers have units \(10^{-9}\). The multipliers are affine in \(a\) on a table. The separate tables may have distinct multipliers at a common face. The comparison is valid up to all closed faces.

| Directory | range of \(w\) | tables | elementary cells |
|---|---|---:|---:|
| tables4400 | \([0,.44]\) | 15 | 15 |
| tables5200 | \([.44,.52]\) | 38 | 70 |

For each table \(t\), let \(U\) be the exact upper bound returned by spectrum/adjacent.py on the spectral matrix of Adjacent.md. Apply lead/AdjacentSpace.py to the lower threshold \(U+1/1000\). Its spatial expression \(P\) obeys \(\mathbb E P\le D_9+U\) at a stationary point by the row inequalities. In particular the stationary row with the antipodal average of \((1+h)^8(sh+j)\) has spectral side \(as((1+a)^8-(1-a)^8)/2\). Their difference in expectation is \(2asD_9'(a)/9\), which vanishes. The spatial lower bound therefore implies the claim.

The verification uses all integer Fourier degrees and a continuous parameter interval on every table. The initial numerical search used a truncation at degree 140, local spatial refinement, and intermediate knots. Those approximations do not enter the final checks. Only tables4400 and tables5200 contain the final data.

## Exact coverage

The checker first requires every input box to lie inside the designated closed box. For each axis take the sorted set of all target and input endpoints. For the product of any three consecutive endpoint intervals, count the input boxes containing the entire product, including both endpoints on each axis. The count must be exactly one for every such full-dimensional product. This covers all seams and exterior boundaries because the products are closed. It also proves disjointness of the interiors of distinct boxes.

## Reproduction

Run from the round directory with standard-library Python. The required local sources are high/joint/checktiles.py, high/joint/checkstrip.py, spectrum/adjacent.py, spectrum/primary.py and lead/AdjacentSpace.py. No floating-point solver is used. Each run validates coverage and recomputes all spectral and spatial bounds from the table files. The two commands write manifest4400.json and manifest5200.json beside the checker, recording the SHA-256 hashes of the raw table bytes and verifier sources, exact bounds, and counts returned by the spatial verifier.

    python -B high/joint/checktiles.py 4400
    python -B high/joint/checktiles.py 5200

The optional argument --inventory reports only the coverage multiplicities, without recomputing any inequality. The files checkstrip.py and recheck.py also served during discovery. The former handles a single uninterrupted strip, while the latter supports staged rechecks. For independent reproduction use checktiles.py, which ignores cached results. The two complete evaluations at generation and recheck time used the same verifiers.
