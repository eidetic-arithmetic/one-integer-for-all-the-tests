# Joint polynomial and phase rank — scope and verification

**Written analytic research draft — December 25, 2026.** This is not a complete independent analytic proof audit, formal verification, peer review, or originality assessment. The exact earlier finite certificates and their receipts remain unchanged. No new author-supplied executable proof certificate accompanies these analytic sections.

Pinned Math revision: `2396e14b81a73cabbc44e090ef7a04cd0dce6909`, source directory `research/dynamical-recovery/`. The new public name distinguishes this edition from all prior exact manuscript versions.

| Public artifact | Private source name | Original Git blob | Bytes | Mode |
|---|---|---|---:|---|
| joint-polynomial-and-phase-rank.tex | the-fifth-singular-sample.tex | `7f8163324f54e2c6135789b76bf7d4d4a86fa346` | 171897 | 100644 |
| joint-polynomial-and-phase-rank.pdf | the-fifth-singular-sample.pdf | `6aaddcabad0e669ae16dde5796193fce8f9e6c6d` | 581416 | 100644 |

## Mathematical scope

- `e40eceeef6755950ba0be4d4b7181e49b36dbfe9` and `24297c0dd411ded9de5d94bbbee15f27274acc87`: signed pole/numerator energy at every prescribed starting knot and across both lists; finite odd-order parity price in the one-outlier case; an explicit example showing unbounded numerator energy at fixed aperture on singular lists not assumed first.
- `d0e9e2df5e928a6e492de62240d4f3d70cb2fde0` and `c7c9ba3e31ca6c5f0a4158cc03b6e9713c681141`: choose a first compactified zero maximizing total distinct locations; corank one, boundary identities for a joint Hermite reduced polynomial, rank-one inverse-phase product, shared count of extra zeros and inactive coefficients, and difference collisions in the distinct-frequency case.
- `7f4b4c01cf1c517909b7db96c88783e80580c678` and `2396e14b81a73cabbc44e090ef7a04cd0dce6909`: projected rank inequalities and then the claimed absolute $\eta>0$ with $\operatorname{rank}_{\mathbb R}\operatorname{Im}(e^{i\theta} C)\ge\eta n$ at the selected first zero for every phase and all $n\ge4$. The proof uses opposite inactivity and zero counts, a conformal disk to handle the lost locations, then interpolation at simultaneous clusters and an odd Fourier grid. The theorem does not provide a numerical constant $\eta$.

Here $C_n$ is the first-zero aperture for the compactified normalized determinant allowing ties on both sides; the selection hypothesis in Section 21 is essential. It is not automatically a claim about every singular matrix, every first-zero configuration without selection, or the distinct-list infimum. The general one-outlier extremal principle and the exact unrestricted order-seven threshold remain open.

## Fresh independent scalar and grid checks

Exact rational arithmetic verified the three strict scalar inequalities in the disk arguments of Section 22. The Machin identity with alternating Taylor bounds gives
$$
 \pi>1231847548/392109375>157/50 .
$$
Using the first three terms of $2\sum_{k\ge0}(1/3)^{2k+1}/(2k+1)$ and the first five terms with $8/17$ instead gives
$$
 \log2>842/1215,\qquad
 \log(25/9)>38161869918128/37355181096555 .
$$
Substitution of these rational bounds yields positive lower margins
$$
 \log2-2/\pi>10694/190755,\qquad
 (1-1/(2\pi))\log(25/9)-(29/20)(2/\pi)(11/12)
 >96320900145503/7819684576212180.
$$
The preimage inequality $(29/20)(9/25-(9/25)^3/4)>1/2$ has exact margin $6359/1250000$. In the circle integral, $\sin s-\sin(3s)/4=\sin s(1/4+\sin^2s)$, giving angular mean $11/(6\pi)$ for its absolute value.

The grid rank estimate also follows directly by Fourier orthogonality: for odd $L$, the complex matrix with entries $e^{i(2\pi jk/L+\alpha_j+\beta_k)}$ has norm $\sqrt L$, and its imaginary part has at most that norm. Expanding the squares of its imaginary entries gives Frobenius norm squared $L^2/2$ plus an error of absolute value at most $L^{3/2}/2$, by Cauchy–Schwarz for the doubled-frequency Fourier matrix (odd $L$ makes the doubled-frequency permutation invertible). Deleting $o(L)$ rows and columns costs only $o(L^2)$ squared entries; exponentially small entrywise errors on an $O(L^2)$ grid do not change the asymptotic rank lower bound. This checks the local matrix estimate, not the analytic construction of the grid.

The manuscript's hypotheses and main proof structures were inspected. The rational computation and grid calculation are independent checks of local ingredients, not a full verification of the strip count, annular root count, analytic interpolation, or selection arguments.

## Notation warning in Section 20

In the paragraph “A test on the roots alone,” the shorthand must have $J/T$ equal to the square root of the displayed energy lower bound. In other words, if $M=\max\{j_{l/2,1}^2/T^2,\ \pi^2/b^2+p(p-1)/T^2\}$ then use $J=T\sqrt M$, so that $\sqrt E\ge J/T$. Reading the preceding phrase literally as $J=\sqrt M$ is inconsistent with the stated dimensions and with the proof's final substitution. The exact original manuscript is preserved; this note flags the normalization for readers. This root-only estimate is separate from the Section 22 phase-rank argument.
