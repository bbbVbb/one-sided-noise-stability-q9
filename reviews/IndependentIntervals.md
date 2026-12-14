# Cross-check of the high-correlation spatial certificates

Run this check from the repository root with Python 3.12 and Node.js 24 on PATH. Pass the directory containing the order-nine verification entry point as its only argument.

~~~text
python -I -B reviews/Directed.py .
~~~

The script copies input tables to a temporary directory after checking their hashes against the K, L, N and S parameter lists. It replaces the verifier's midpoint-radius arithmetic with a different interval implementation. The interval endpoints are IEEE 754 binary64 numbers. The code obtains the immediate successor and predecessor by manipulating the binary representation, with a separate case for zero. Each arithmetic operation encloses its result by widening the rounded lower and upper endpoints by one step. All four products or quotients are taken into account, and denominators must be strictly positive throughout. Constants representing inexact decimal inputs are widened by two steps. Both endpoints of each statistic interval are checked.

The extra dummy coordinate is independent of the function. Thus each pair of conditional means lies on its diagonal, where child squares 0 and 3 have union covering the entire parent diagonal. For a label pair with reversed signs, the added label has the same even part and opposite odd part. The check includes all four ordered pairs, with no reliance on symmetry to omit one. The original polynomial and subdivision logic is retained, including all 16 vertices per accepted box.

The script also checks the third and fourth moment thresholds where applicable and the entropy constant against rational bounds. It recalculates the 128 supporting lines in each endpoint test by exact fractions using the proposed positive parameters and compares both rounded values.

This test addresses numerical enclosure, label coverage and the supporting lines. It reuses the original spatial formulas, tree subdivision, and final quartic tests. It does not independently establish every mathematical reduction, the spectral bounds, or the transfer between consecutive centers. It is not a formal proof.
