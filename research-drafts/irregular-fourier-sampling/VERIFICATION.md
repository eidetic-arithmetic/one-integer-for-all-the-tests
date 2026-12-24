# Verification notes — December 24, 2026

Written mathematical draft, computer-assisted. This receipt is a fresh replay of all nine original checking scripts, not a Lean proof, a full independent reconstruction of every argument, or a claim about priority over all earlier literature.

Source pin `fb8c61daf74757a517cf3c3bab1f6fce405e9d0c`, directory `research/dynamical-recovery/`. The PDF is the original 14-page artifact, with readable extracted text; it was not rebuilt. Two cited proof notes are exactly the same blobs at the manuscript's cited source commit `c9ab10c50`. All thirteen Git blob hashes and SHA-256 checksums were recomputed from the exact retrieved source bytes.

| Artifact | Git blob | Bytes |
|---|---|---:|
| the-first-singular-sample.tex | `07dc4892e530cee8546d635d3608d926e4ea578e` | 45,474 |
| the-first-singular-sample.pdf | `ccec03f7b649a8e8c72750a3f08691376803e106` | 339,219 |
| fourier.md | `6824196ad074e368719163a053bf48a839630531` | 14,085 |
| growing.md | `300a55a1ea560bc83c3cb097b2efdda4bf7ce672` | 15,309 |
| four_nodes.py | `0aa99305b454a8e46eebf5fa63af506c79cd7d3a` | 3,271 |
| cosine_moments.py | `064969bef649f22a7cfe93ead37945d9b101b06f` | 3,585 |
| ten_slots.py | `75a7e12008e3b7f62d5ea961c2913c980d9d15e8` | 6,922 |
| many_nodes.py | `a83d96ef37d49f857dad7e66e41c03c5098cd0e9` | 4,058 |
| moment_check.py | `25b45f0223f0ef6c90e1487def5f3ce14f4416e5` | 5,745 |
| eight_moments.py | `d4b0861745cbf2eefac48a6890fbfc95937cb848` | 6,114 |
| same_moments.py | `06c63c69642a7851192bea597b157f3bde21dfc0` | 3,525 |
| aperture_check.py | `f407e5f61d0f23dc192e8734793c43238d77a396` | 2,694 |
| check_fourier.py | `36d5ac6fd4d5c5fa9345bbe1b453e23079ca0e5a` | 2,462 |

## Fresh exact certificates

Python 3.12.16, python-flint 0.9.0, NumPy, mpmath, assertions enabled; BLAS and OMP each one thread. For in-memory execution the module contents were loaded by name in dependency order and the exact main sections run, with no changes to the checker code. All four proof certificates passed:

- `four_nodes.py`: 256 symmetry representatives; 1,048,544 checked Bernstein coefficients excluding just the two paired exceptional representatives. Least value rounded down in millionths = 6256, exceeding 0.006. Exact derivative-tail inequality also passed.
- `cosine_moments.py`: all 1,620 Bernstein coefficients of the cosine minorant positive, and full character-column orthogonality through degree ten.
- `ten_slots.py`: all orders five through fifteen passed (656,740 label lists across orders, 1,452 final boxes covering all 57,171,538,650 ordered pairs, including symmetry reductions). Table matches the manuscript exactly:

| Order | Label lists | Final boxes | Lower bound in millionths before rounding loss |
|---:|---:|---:|---:|
| 5 | 1572 | 75 | 14168 |
| 6 | 4173 | 188 | 13984 |
| 7 | 10091 | 104 | 13219 |
| 8 | 22636 | 190 | 12350 |
| 9 | 47656 | 106 | 12082 |
|10|95102|122|13120|
|11|95102|108|13095|
|12|95102|116|12650|
|13|95102|136|12783|
|14|95102|147|12545|
|15|95102|160|12045|

The integer rounding allowance is below 0.002, preserving the claimed 0.01 bound.
- `many_nodes.py`: all 100,800 dimension/variance coefficients passed; weakest bound rounded down in millionths = 32958, above 0.0329. Together with the analytical reduction, the certificate covers every order at least sixteen without enumerating all dimensions.

The separate `moment_check.py` checked exact identities in orders 3, 4, 5, 6, 7, 8, 10, 11, 13, 15, 16, 17 and 31. Its balanced-sample coefficient was positive through order 16 in the tested range and negative at 17 (-905 millionths rounded down), as predicted; this is why a different bound based on the underlying population variance is needed. This does not contradict the all-dimension claim.

## Numerical and exact-input diagnostics

- `aperture_check.py`: numerical root 8.98681891581812835061576; endpoint checks for orders 3 through 15 and six sign-change bisections on distinct order-four lists passed. For cluster spacing $10^{-10}$, the observed singular aperture is about (1.7973637834931\cdot10^{-9}) above the candidate. This numerical observation is not the proof of universal sharpness (the written argument uses the beta-density limit and exact coefficients).
- `check_fourier.py` and `eight_moments.py`: high-precision SVD and subset-volume/moment checks passed, including 12 singular-value test grids with correction factors. At cluster spacing $10^{-12}$, the raw ratios for the fourth and fifth singular values to the monic predictions are about (9.2293\cdot10^{-12}) and (7.2340\cdot10^{10}); with the correction they are about 1.2081 and 0.55266. The numerical SVDs are diagnostics rather than symbolic lower bounds.
- `same_moments.py`: all ten exact rational matched-input cases across the two exceptional indices passed, including the symbolic digit-class construction. At $h=10^{-10}$ the order-four correction factor ratio exceeds 11,785. The exceptional inputs are encoded using symbolic power sums, not explicitly expanded to the enormous number of distinct points.

The limited mathematical review traced the orbital-integral reduction, special order-three trigonometric identity, order-four cosine alternant and Bernstein tail, all-order moment-kernel and grouped variance bounds, volume-to-spectrum step, and matching-moment lower examples. The cited HCIZ identity and earlier generic-rank and strong-coupling context were checked against their primary sources. No fresh independent proof of the external orbital-integral identity or comprehensive literature audit is claimed. The original source and appendix certificates are provided for adversarial review.
