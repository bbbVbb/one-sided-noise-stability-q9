# Order nine · v1.1.1

Fangge Cui · 16 December 2026 · Revised preprint

[Paper](OrderNine.pdf) · [LaTeX source](OrderNine.tex) · [Verification archive](OrderNine-verification.zip) · [Changes](CHANGES.md) · [Checksums](SHA256SUMS)

This revision builds on [the prior manuscript](https://github.com/bbbVbb/one-sided-noise-stability-q9/tree/de4d81c91f596e202acb8e74beb71b349d9d6690). Read OrderNine.pdf together with OrderNine-verification.zip. The entry point for every run is this zip. Do not copy the earlier repository working tree. To build from source use tectonic OrderNine.tex with the usual LaTeX article, AMS, geometry, booktabs, xcolor and hyperref packages.

## Reproduce

Check SHA256SUMS here and again in the extracted OrderNine-verification directory, e.g. with sha256sum -c SHA256SUMS. Use Python 3.12, NumPy and Node.js on PATH with assertions enabled. Set OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS to 1 for serial linear algebra. From OrderNine-verification run

~~~sh
python -B revision_check.py
python -B examples/two_points.py
python -B examples/bridges.py
python -B examples/worked_cell.py
cd code
python -B reviews/Integrity.py
python -B verify.py inventory
python -B reviews/CheckCoverage.py
~~~

These are the checks recorded in serial.log after clean extraction (CPython 3.12.16, NumPy 2.3.5, Node 24.24.0 available). The two E examples include 1,100 and 1,856 matrices and 1,932 and 2,021 spatial leaves. The 33 bridge intervals use archived spatial thresholds. The smallest weighted lower bound among the four groups is 0.000080046285 in L.

For the complete proof computation run the following from that same extracted code directory. The expected last line is PASS ALL SEVEN STAGES.

~~~sh
python -B verify.py all 1
~~~

The seven stages, the alternative spatial implementation and the dyadic backend were not repeated for this revision. Use the archive README for the optional checks. Its runs directory and code/logs contain historical records. Read code/Errata.md with the earlier notes, especially Binary64 radius and the S transcript code/flipplus/Scheck.log. Keep new logs outside the extracted archive. The optional historical replay_check.py writes logs and is unnecessary for the main run.
