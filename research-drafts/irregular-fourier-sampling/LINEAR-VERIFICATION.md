# Linear exclusion and sharp one-outlier comparison — scope and verification

**Written analytic research draft — December 25, 2026.** This is not a complete independent analytic-proof audit, formal verification, peer review or originality audit. No new author-supplied numerical certificate accompanied the four analytic continuation commits. The previous finite integer certificate replays remain as recorded in their own receipts.

Pinned Math revision: `331f104dc37968f78c939aa9dc363b4013d5a46a`, source directory `research/dynamical-recovery/`. Exact original manuscript filenames are retained in this provenance table; the new public name distinguishes this edition from the earlier immutable order-five/six versions.

| Public artifact | Private source filename | Original Git blob | Bytes | Mode |
|---|---|---|---:|---|
| linear-exclusion-and-one-outlier.tex | the-fifth-singular-sample.tex | `416447834d11c72ef81b4d67b6e97dce50fae06c` | 137341 | 100644 |
| linear-exclusion-and-one-outlier.pdf | the-fifth-singular-sample.pdf | `644fab861dd8b470f51965d48d7f9f8cc9b08020` | 518653 | 100644 |

The new Sections prove (in the written argument) the following separate statements.

- `f74f2110191244c8a335d0d82b770461b9462be2`: for two arbitrary normalized real knot lists, including ties after Vandermonde normalization, explicit real nonvanishing below $n\sup_{r>0} r/(2\cosh(2r))$, and complex nonvanishing below $n/(4e)$. The method uses the compact-group heat kernel, a holomorphic logarithmic gradient on a shrinking complex tube, a curvature damping identity and the speed of its Hermitian part.
- `0d878d521527299548e2dc556a20e5e87a2c8246`: quantitative normalized orbital volume lower bound in the stated tube regime, a sharp initial norm-speed test that does not see multiplicities, and a time-dependent speed condition.
- `e1295752297ecb545e9bdb2239b8d10e54c5a638`: with one **fixed confluent single-outlier** list, the convolution/Dirichlet energy identity gives the Bessel lower bound against arbitrary opposite knots and equality precisely at balanced endpoints in even order.
- `331f104dc37968f78c939aa9dc363b4013d5a46a`: in sufficiently large odd orders the semicircle parity and ground-state spectral gap argument removes the limiting error and gives the exact critical odd reference root, with endpoint/midpoint rigidity. No explicit small odd-order range is obtained.

## Fresh independent exact arithmetic checks

For the real bound take $r=3/5$. Using the positive Taylor series for $\cosh(6/5)$, sum terms $k=0,\ldots,4$ exactly and use the first remaining term at $k=5$ times a geometric bound with ratio $36/(25\cdot11\cdot12)$ for the tail. Exact integer/rational arithmetic yields
$$
\sum_{k=0}^4\frac{(6/5)^{2k}}{(2k)!}=\frac{24755033}{13671875},\qquad
\cosh(6/5)<\frac{8416719239}{4648437500}.
$$
Thus the scalar ratio at this radius exceeds $1394531250/8416719239>33/200$, since their difference is the positive fraction $1154515113/1683343847800$. This proves the stated numerical constant conditional on the analytic heat theorem; it does **not** certify the heat argument. The complex constant follows by taking $r=1/2$.

The two Casimir identities used in that proof were separately tested on all matrix units in dimensions 2 through 5 with exact doubled-normalization Gaussian integer arithmetic: 54 matrix units, each with two identities (108 equalities), all passed. In detail, using the skew-Hermitian basis with diagonal $iE_{aa}$ and off-diagonals $(E_{ab}-E_{ba})/\sqrt 2$, $i(E_{ab}+E_{ba})/\sqrt 2$, the tests used doubled weights 2 on the diagonal and 1 on the unscaled off-diagonal matrices. They checked the sums $-2\operatorname{tr}(M)I$ and $-4nM+4\operatorname{tr}(M)I$ for the product and double-commutator respectively. These are finite sanity checks; the written general identity is an expansion in matrix units.

The earlier analytic reference family and its root formulas are included in the same exact manuscript, along with the previous finite-order source arguments; the existing finite checkers and receipts remain available in this directory. The new conclusions have been read at the level of their stated hypotheses, proof structures and algebraic normalizations. Full independent reconstruction of the analytic estimates is not claimed.

**Boundary:** unrestricted exact order seven and the global one-outlier extremizer conjecture remain open. Neither a positive normalized determinant lower bound nor a sharp one-outlier theorem implies a spacing-independent lower bound for the raw determinant. The odd-order rigidity is sufficiently large odd orders only.
