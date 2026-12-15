# Changes from v1.1.0

The source inputs are manuscript/OrderNine.tex (SHA-256 927d4b6be51a5aa1a09dde4781343311dfd178bc82a8edbed99d84131a599411) and manuscript/OrderNine-verification.zip (c81603c2cb00becbf5ae366759ff4a5e35ecbada52b61a025207e2583de4b19d).

* Page 12 derives the mode 0 triple bound from the fourth and sixth sums and identifies the actual constants.
* Page 20 separates the integer square root upper estimate from the final rational mesh.
* Pages 28–30 point explicitly to the radius correction, the verified archive and one-worker commands. The layout uses XeTeX defaults and moves the example commands together.
* The verification archive adds revision_check.py and revises its root instructions and manifest. All original code, tables, examples and run files are byte-identical to the specified zip. The original code manifest remains in force. No statement, multiplier or acceptance tolerance has changed. See serial.log for the new, limited replay.

* The discussion of related work now cites [Vu Khac Ky, Section 1.3](https://arxiv.org/abs/2612.22557v1) for the reported higher-order comparisons. Neither comparison is an input to this proof.
