# Unrestricted Fourier order-nine and order-ten positivity through eleven

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme**

**Research draft, 27 December 2026 UTC.** Exact source pin `b71a940e35119edcd0ad578a45dc7c83e4923d1b`; written result from the 26 December order-nine research checkpoint. This package exports only the completed aperture lower-bound argument, not the incomplete exact-first-zero chart computations.

For arbitrary normalized lists of length nine or ten, including ties, the theorem in [aperture-eleven.tex](aperture-eleven.tex) proves $\Re F_n(x,y;q)>0$ for $0\le q\le11$. Compactness gives strict lower bounds $C_n>11$ and $Q_n>11$. **This does not settle the exact unrestricted first zero at order nine or ten**; the [earlier seven/eight and endpoint/reflection results](../orders-seven-eight-2026-12-26/README.md) remain distinct.

The exact degree-fourteen minorant and moment certificate are explained in [high-method.tex](high-method.tex), using the preceding [degree-ten argument](short-proof.tex) and [first singular sample](../the-first-singular-sample.tex), Sections 5–6. [high-minorant.py](high-minorant.py) and [exact_dot.py](exact_dot.py) implement the coefficients and rational/integer-certified word arithmetic. Source-reported runs [order nine](logs/high11-fast9.txt) and [order ten](logs/high11-fast10.txt) accepted respectively 4,035 and 8,824 groups, with positive scaled margins 346,467,195 and 43,852,002 (scale squared 16 trillion). The Python import dependencies are included, byte-for-byte.

Run from this directory with NumPy and python-flint, e.g. `OPENBLAS_NUM_THREADS=1 python3 -B high-minorant.py 11 9 10`. The certificate can require substantial RAM/time. The source logs report original results; no fresh full numerical or independent mathematical audit is asserted by this publication. The proof files are TeX fragments and are intentionally not a standalone PDF. [Exact source manifest](SOURCE-BLOBS.tsv) · [Checksums](SHA256SUMS).
