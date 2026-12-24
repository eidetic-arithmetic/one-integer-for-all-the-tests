# Fifth singular sample — verification notes, December 24, 2026

**Written computer-assisted research draft.** Fresh replay of the proof-critical integer certificate and of independent numerical example checks passed. This is not a full independently reconstructed proof, Lean verification, peer review, or comprehensive originality search.

Source pin `e82b5816799e611d24a616a2018163e4116a6809`, directory `research/dynamical-recovery/`. The manuscript and code are from the order-five closure and continuation (commits `02cfa046`, `eeaf2e05`, `2c755e9b`). All four source blobs and SHA-256 checksums were recomputed from retrieved bytes. The exact original 11-page PDF has readable extracted text; it was not rebuilt. The earlier manuscript and growth note cited at `07521ed108143a574c746ab4587740297c7067e9` match the already-public local files exactly.

| Artifact | Git blob | Bytes |
|---|---|---:|
| the-fifth-singular-sample.tex | `3418b8dcec77cd92ba79c3c166dbdbc56d2561ae` | 36,069 |
| the-fifth-singular-sample.pdf | `d5542ac00ea216193b1d60e677b0d3318b5a26c8` | 294,983 |
| five.cpp | `0c13d732838295ba1c8783c434a44e5cf14e5ad7` | 6,181 |
| fifth_examples.py | `e8250730b996992c73670beecba4c32e1b1e24b4` | 1,894 |

## Full fresh GMP replay

On 64-bit Linux, the independently retrieved exact `five.cpp` was compiled assertion-enabled:

```sh
g++ -O3 -std=c++17 -fopenmp five.cpp -lgmpxx -lgmp -o /tmp/five
OMP_NUM_THREADS=4 /tmp/five
```

Exit 0, wall 44.170 seconds, user CPU 2m42.405s. All 26 aperture node layers completed. The output began `nodes 891 blocks 10` and ended:

```
low 102970794273171 bad 0 zeros 1
```

The reduction covers 10,332,036 node pairs with aperture and 275 boxes with 76,982,400 coefficient labels (one exceptional label omitted and restored analytically). Each box has one separating direction with the prescribed margin, rather than a single common direction on the whole shape cube. The observed lower certificate margin, zero failed boxes, and one exceptional zero exactly match the manuscript.

## Small independent rational checks

The inverse Bernstein collocation matrix was multiplied by the exact degree-five collocation matrix over the rationals; their product is the identity. The largest numerator row norm is 8048, below 8160. The two simplex sixth central moments evaluated exactly as 34/65625 and 67/131250. The stated analytic interpolation error computations give shape coefficient 0.0004364171763935281 (below 0.00044) and aperture coefficient 0.0000643910548774993 (below 0.00007). The displayed accumulated conversion-roundoff bound was checked by integer/rational arithmetic. The 60-decimal truncated value of pi was bracketed rigorously using the first fifty terms of each alternating arctangent series in Machin's formula. Independent enumeration confirmed 891 canonical node triples and ten box triples.

## Direct numerical examples

With mpmath, the exact original `fifth_examples.py` executed with exit 0. Its five grouped-simplex integral comparisons and five direct distinct-list determinant roots (130-digit working precision) passed. The slope estimates for $q(h)-4\pi$ divided by $h$ were:

| h | slope | error from $10\pi$ |
|---:|---:|---:|
| $10^{-2}$ | 32.1546616056613 | 0.738735 |
| $10^{-4}$ | 31.4231537858053 | 0.00722725 |
| $10^{-6}$ | 31.4159987926876 | 0.0000722568 |
| $10^{-8}$ | 31.4159272584643 | 0.000000722566 |
| $10^{-10}$ | 31.4159265431236 | 0.00000000722566 |

All five even/odd family root comparisons and quadratures for $m=2,\ldots,6$ passed. In particular, at $m=3$ the proposed symmetric rank-one upper bound for order six is 11.5269183938. These are numerical diagnostics; the paper's all-order symmetric-family statement and the sharp order-five distinct-list branch rely on the written proofs.

The limited mathematical review traced the beta-integral limit, the complex interpolation argument and rounding bounds, the dilation mixture and first-zero comparison for symmetric rank-one spectra, local first variation, and the fifth exterior-power moment argument. The proof notes preserve the previous cited HCIZ identity and growth estimates. At the endpoint the product of the largest five singular values has exact moment budget ten; for the individual fifth singular value the written lower bound excludes nine but ten-moment sufficiency remains open. No compact-group spectral-gap implication is claimed.
