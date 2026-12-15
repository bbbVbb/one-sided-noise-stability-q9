# One-sided noise stability of balanced Boolean functions through order nine

**Fangge Cui** · 16 December 2026

**Revised preprint · v1.1.1**

[Read the paper (PDF)](manuscript/OrderNine.pdf) · [Download the verification archive](https://raw.githubusercontent.com/bbbVbb/one-sided-noise-stability-q9/main/manuscript/OrderNine-verification.zip) · [LaTeX source](manuscript/OrderNine.tex) · [Checksums](manuscript/SHA256SUMS)

The paper and verification archive form a single proof. Start with the PDF and the archive's top-level `README.md`. The archive contains the technical appendices, certificates, programs, and corrections to the earlier notes. For the revised checks, extract the archive and run the instructions there. The original proof notes and calculation tree below are preserved for comparison.

For a balanced Boolean function on a finite uniform cube, how large can the ninth moment of its noisy conditional probability be? The comparison here bounds the moment of a **single output label**, with a quantitative gap for functions that differ from every signed coordinate.

[Earlier proof notes](Paper.md) · [Global minimum and constants](orbitplus/Synthesis9.md) · [Verification log](logs/isolated.log) · [File digests](SHA256SUMS) · [Citation](CITATION.cff)

## Result

The theorem covers the one-sided moments of orders **4, 5, 6, 7, 8 and 9** as part of a single result for every real exponent from 2 to 9. This is the high-order range of the [asymmetric stability conjecture stated by Lei Yu](https://arxiv.org/html/2104.08740v1). The ninth-order estimate and the second moment give all intermediate real orders by [interpolation](Paper.md#9-the-intervening-real-powers-and-equality).

Let $f:\{-1,1\}^n\to\{0,1\}$ have uniform mean $1/2$. In each coordinate the noise operator $T_\rho$ keeps the input sign with probability $(1+\rho)/2$ and flips it otherwise, independently across coordinates. Write $a=|\rho|$, $p=(1-a)/2$ and $\delta$ for the minimum probability of disagreement with a function $(1\pm x_i)/2$.

The proposed computer-assisted proof gives, for every $n\ge1$, $-1\le\rho\le1$ and real $2\le b\le9$,

$$
\frac{p^b+(1-p)^b}{2}-\mathbb E[(T_\rho f)^b]
\ \ge\ \frac{\delta\,a^2(1-a^2)}{320000}.
$$

For $0<a<1$, only signed coordinate indicators attain the upper bound on the moment. The proof treats the ninth moment first, then uses the second moment and interpolation. The main argument is in English. Some technical appendices and check reports are in Chinese.

**Status.** This is a research result submitted for public scrutiny. The mathematical derivations, finite certificates and verification code belong together. The checks are reproducible computations. The full argument has not been formalized in Lean or externally peer reviewed.

## Citation

Fangge Cui (2026). *One-sided noise stability of balanced Boolean functions through order nine*. [Proof notes and verification data](https://github.com/bbbVbb/one-sided-noise-stability-q9).

The [eighth-order notes](prior/Paper.md) and [order 8.1 notes](Background81.md) document earlier stages of the argument. For the current theorem and the parts of those notes it uses, see [the ninth-order proof](Paper.md).

## Reproduce the checks

For v1.1.1, follow the [verification instructions](manuscript/README.md) and see [the changes and scope of the replay](manuscript/CHANGES.md). The commands below apply to the earlier calculation tree preserved in this repository.

### Earlier calculation tree

Extract a source archive or clone the repository, preserving file bytes. From the repository root use 64-bit Python with NumPy installed and `node` on PATH. The reference environment is Windows, CPython 3.12.14, NumPy 2.3.5 and Node.js 24.22.3. Keep assertions enabled. No optimization solver, previous checkout or network connection is required for the verification.

~~~sh
python -B verify.py all 4
~~~

The last number is the worker count. A complete run exits with code zero and prints `PASS ALL SEVEN STAGES`. A single stage can be run with a command such as `python -B verify.py middle 4`. The quick `inventory` command checks only file presence and selected parameter covers.

The [recorded run](logs/isolated.log) uses 12 workers. The [evidence check](reviews/Evidence.py) compares the individual table records with a separate run, verifies input digests and repeats selected tests. The following short commands check the archive, evidence and several identities without replaying all the spatial subdivisions.

~~~sh
python -B reviews/Integrity.py
python -B reviews/Evidence.py
python -B reviews/CheckCoverage.py
python -B reviews/CheckBlend.py
python -B reviews/CheckTime.py
python -B reviews/FourBits.py
~~~

## How the proof fits together

The [revised manuscript](manuscript/OrderNine.pdf) and its [verification guide](manuscript/README.md) take precedence over the earlier notes linked below.

Read [Sections 1–2](Paper.md) first. For a fixed function minimize $D=256\Delta_9$ on the entire intermediate interval. Its two endpoints have direct estimates. At every interior minimum, including one on a certificate boundary, the derivative vanishes. Thus a stationary estimate is used only where its hypothesis holds. Appendix notation varies. For example, $w$ denotes the first-level mass of $2f-1$, while $W$ in a slice calculation may denote its residual mass after removing the largest coordinate.

| Stage | Reference result | Where to read |
|---|---|---|
| `base` | 17 programs. First-level bounds, near-coordinate estimates, both outer limits, majority neighborhoods, early slice estimates and an auxiliary anchor. | [Bands](prior/audit6/small/Bands.md), [low](low/LowNine.md), [high](high/HighNine.md), [majority](major/Major.md), [near](near9/Near9.md), [slice mass](rev9/Level.md), [upper end](rev9/High.md), [patch](rev9/Patch.md), [74 boxes](nearjoint/NearJoint.md), [49 boxes](nearjoint/Projection55.md), [direct](rev9/Band.md) |
| `ends` | 8 + 32 tables, 18,218 spatial leaves. Covers $.28$ to $.425$ and $.945$ to $.99$. | [Low band](outskirts/LowBand.md), [primary verification](spectrum/VerifyOuter.md), [spatial tests](center/Spatial.md) |
| `small` | 14 + 53 tables, 113,332 spatial leaves. Here "small" refers to $w\le.52$. | [Basic rows](Background81.md) Sections 4–7, [adjacent levels](spectrum/Adjacent.md), [spatial and spectral results](high/joint/Results.md), [review](red/AdjacentReview.md) |
| `add` | 5 programs. Two medium-coefficient pieces, upper continuation and first absolute moment proof. | [33 boxes](nearjoint/Projection50.md), [49 boxes](nearjoint/Adjacent40.md), [block proof](orbitplus/Block.md), [13 direct boxes](rev9/band40/Whole.md), [smoothing](low/m10/FirstLevel.md), [audit](low/m10/Audit.md) |
| `slices` | 133 + 85 rows. Uses $m\in[.30,.40]$ and two ranges of $w$. | [Lower range](rev9/m30/Thirty.md), [upper range](dual/High30.md), [block audit](orbitplus/Audit30.md) |
| `middle` | 95 D + 35 E tables, 225 closed cells, 252,495 spatial leaves. Entire $.425\le a\le.85$, $m\le.30$, $.52\le w\le.677$. | [Shared vectors](red/ConeReview.md), [band inequality](counter/Band.md), [C](spectrum/PowerC.md), [D](spectrum/PowerD.md), [E](spectrum/PowerE.md), [space](center/powerC.md), [space review](dual/MidSpace.md), [spectrum review](high/gram/MidReview.md) |
| `high` | 4 programs. Includes all spatial endpoints and transfer across $.85\le a\le.945$ for the last coefficient range. | [Assembly](span9/KLSN.md), [N](low/m10/N.md), [L](span9/HighL.md), [S](flipplus/S85.md), [K](span9/HighK.md), [fourth moments](span9/Four.md), [derivatives](span9/ODE.md), [rounding](near9/StrictSpace.md) |

The old `Background81.md` supplies the basic formulas with $R(t)=(1+t)^9$ and divisor 9. Its older region list and polynomial approximation do not set the scope here. The ninth-order proof uses no nonintegral surrogate and no symmetric extremal theorem. The new middle rows activate row 23 and add seven adjacent-degree rows, the common Gram matrix constraints, local second-level controls and, only for type E, a spectral slack at slot 74. That slot is deleted before calling the same spatial checker. See [the driver](verify.py) for the exact numerical inputs. The optional earlier anchor at $.335$ is retained as a cross-check.

The settings $m,w$ in the theorem refer to the sign function $g=2f-1$. In a coordinate slice appendix $W$ can instead mean the residual mass $w-m^2$. In the four high-correlation checks the auxiliary bit is irrelevant and $W=w$. The density symbol $d$ in some appendices equals $(1-m)/2$. In others $d$ indexes Walsh degree. Use local definitions.

## Cross-checks and limitations

| Command or note | What it checks |
|---|---|
| `python -B reviews/MidAll.py 4` | Finite spectral checks for [130 middle tables](logs/mid-all-cross.log), with 331,548 control matrices. See also the [tail estimates](reviews/TailFinal.md). |
| `python -B reviews/Dyadic.py 4` | [Integer intervals](logs/dyadic.log) at all 70 distinct high-correlation endpoints. See the [rounding analysis](reviews/Binary.md) and the [separate dyadic review](reviews/DyadicAudit.md). |
| `python -I -B reviews/Directed.py .` | [An alternate interval kernel](logs/Directed.log) with [outward rounding, four ordered labels and rational support-line tests](reviews/IndependentIntervals.md). It shares the spatial formulas with the original verifier. |
| [Integer range checks](reviews/BigInts.md) | Bounds for the signed 64-bit operations in the two-slice calculations. Run `python -B reviews/BigAll.py 4` to compare [all 443 regions](logs/big-all.log) with arbitrary-precision integers. |
| [Closed intervals](reviews/CheckCoverage.py) | Combines the table ranges with the stated auxiliary bounds. The latter are inputs to this test. |
| [Slice coefficients](reviews/CheckBlend.py) and [time coefficients](reviews/CheckTime.py) | Compare the two-slice polynomial coefficients and selected middle-table polynomials against rational reconstructions. |
| [Four-bit comparison](reviews/FourBits.py) | Checks all 12,870 balanced four-bit indicators at order nine for the whole correlation interval using integer polynomial coefficients. This is a low-dimensional test. |

The [two-slice review](reviews/SliceFinal.md) checks the domain and normalization of the slice tests. The [high-correlation review](reviews/HighAnalytic.md) discusses the analytic basis for the spatial calculations. The [proof review](reviews/Manuscript.md) and [extreme-case tests](reviews/Extreme.md) document additional checks. The optional `python -B prior/lead/short.py` concerns the separate upper bound discussed at the end of [the proof](Paper.md).

The [embedded check runner](reviews/RunReviews.py) also executes the documented calculations in seven technical notes. Run `python -B reviews/RunReviews.py 4` after checking the file digests. The description of mode 1 as experimental in [the early protocol](nearjoint/Protocol40.md) predates the [lower](rev9/m30/Thirty.md) and [upper](dual/High30.md) domain proofs used here.

The first comparison with arbitrary-precision integers covered 18 boxes. The full run covers all 443 boxes, with 83,887 accepted leaves and 6,726,625,600 integer positions compared. The arithmetic changes in that run preserve the spatial formulas and subdivision rules.

## File integrity

[SHA256SUMS](SHA256SUMS) lists the repository files except itself. The [replay manifest](logs/payload.sha256) lists the 537 program and data files in the verification snapshot. The original verification and the public replay use the same certificate data. The [second dyadic run](logs/dyadic-replay.log) and the [second spectral run](logs/mid-all-cross-replay.log) agree with the respective original logs, including multiplicities. Worker completion order can vary. The public driver has an updated module description. Three auxiliary search scripts use relative locations for historical inputs. None of the seven verification stages needs those search inputs.

Some appendices record development-stage file hashes or optional experiments. Those hashes describe the versions used at the time of each check. Use the manifests linked above for this release. The archived search history and earlier trial runs are outside the scope of this distribution.

