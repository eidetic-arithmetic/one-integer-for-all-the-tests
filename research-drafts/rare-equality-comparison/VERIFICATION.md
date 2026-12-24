# Verification notes

Private research source pin: `80ad5b462cd825498230e73cc383726c03b23fb1` (source directory `research/realization-limits/`). Manuscript file introduced by commit `01482ca2b7bf7ea77f609ebbfd118bf9992e0989`; checker introduced by `6b181002b01510b4491fc04590e341b8eb03a406`.

| Exact source file | Git blob | Bytes |
| --- | --- | ---: |
| one-comparison.tex | `4a4959b977fc874ac5a83c05f669f253ff4f4617` | 27,757 |
| one-comparison.pdf | `d9d002e174582b7d75d4570606b76f4476a3427e` | 277,367 |
| comparison_check.py | `e72e0d42d50f36238fc007b62f1e1fc608326440` | 6,366 |

The PDF is the exact source artifact (8 pages, readable text); it was not freshly compiled. The Git blob hashes and SHA-256 checksums were independently recomputed from the retrieved bytes.

**Fresh execution, December 24, 2026:** `python3 -B comparison_check.py --perturb` exited 0 on the exact checker. Five three-message examples (6, 12, 27, 66, 168 labels) and five constant-sum examples (8, 14, 63, 19, 24 labels), totaling 38,655 ordered comparisons, passed their response-floor and error tests using rational arithmetic. Six graph-subspace examples (32, 144, 256, 256, 256, 64 labels) passed 110,728 unordered pair tests; the supplied code uses small Gaussian-integer values represented exactly in ordinary floating point and checks the bounds on integer magnitudes. Numerical circle checks at four response floors give 4, 5, 31, and 314 labels, and the regular-polygon dual-area diagnostic runs at sizes 3 through 80. The optional perturbation experiment used 12 configurations of dimension, rank, and cost with 256 draws each. These last two tests and the perturbation experiment are numerical diagnostics, not proofs of the infinite claims.

The mathematical proof was read for coherence and model scope. In the classical upper bound, augmentation preserves correct-answer preference before logarithmic binning; omitting a coordinate uses the line-segment argument. The quantum volume argument compresses each test to the span of the three relevant supports before adding a small multiple of identity, then bins eigenvalues and omits a zero-exponent median. The real two-dimensional claim uses the rank-two perturbed-identity bound and the cited polygon volume-product theorem. The latter two theorem statements were independently checked against their cited primary sources. This is a limited cross-check, not a complete adversarial proof audit or independent novelty search. No Lean verification is claimed.
