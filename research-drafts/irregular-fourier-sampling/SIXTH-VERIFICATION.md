# Sixth singular sample — verification notes, December 25, 2026

**Written, computer-assisted mathematics research draft.** Fresh full proof-critical integer replay and exact rational bounds check passed. This receipt is not a full independent written-proof reconstruction, Lean verification, peer review, or originality audit.

Pinned Math revision `e3f220e4f1574aa78e528b50aa172d5194e3d205`, source directory `research/dynamical-recovery/`. The initial certificate and sharp threshold came from `a6769872e8` and `3d1b4fb0f5`; `e3f220e4f1` adds the all-orders necessary rank-one reduction. Source names are recorded below; the updated manuscript pair is renamed only at the public destination to preserve the older order-five edition verbatim. The exact already-public predecessor manuscripts, proof notes, and order-five checkers remain in this directory.

| Public artifact | Private source filename | Original Git blob | Bytes |
|---|---|---|---:|
| six.cpp | six.cpp | `7f00bafc3c518ab09fc31a2f81727e656d92bfdb` | 6269 |
| six_bounds.py | six_bounds.py | `ba0dcfb3a3f80bdca80ce0027a06b6addf9ba0c5` | 1709 |
| the-fifth-and-sixth-singular-samples.tex | the-fifth-singular-sample.tex | `0e34aa14430373155b394597194fb8cbf75a4a20` | 48122 |
| the-fifth-and-sixth-singular-samples.pdf | the-fifth-singular-sample.pdf | `8a44f9224692cfc56295f4e19292611cacdb1f2a` | 335148 |

## Fresh full GMP replay

64-bit Linux, GMP and OpenMP, assertion-enabled compiler:

```sh
g++ -O3 -std=c++17 -fopenmp six.cpp -lgmpxx -lgmp -o /tmp/six
OMP_NUM_THREADS=4 /tmp/six
python3 -B six_bounds.py
```

The exact retrieved `six.cpp` and `six_bounds.py` Git hashes were checked before running. The GMP executable exited 0, enumerating 924 canonical lists, seven aperture layers, 2,991,450 node-pair evaluations, 42 summary rows, 12,275,284 final labels. One exceptional endpoint corner was omitted (and is analytically zero); all the remaining lower margins were positive. The smallest certificate margin is the exact stated scaled 3199275697 at `u=w=2, k=6`:

```
shapes 924
0 2 6 164640 6981260727 1
2 2 6 614656 3199275697 0
```

The rational script exited 0: exact inverse collocation denominator 727650, row norm 114553/2475 < 47, bound 2.1035137269 < 2.104 on interpolation norm, 15/16384 on interpolation product ratio, rational checks of six simplex beta sixth/eighth moments and exact 79-decimal first-root enclosure. It also compares the integer inverse matrix to the C++ table. The script prints “All rational checks passed.” The numerical decimal displays are not substituted for its exact assertions.

The mathematical result is a sharp order-six lower threshold for distinct real lists and a matching family of singular matrices immediately above; the first zero in confluent normalized shape space is $5+1$ opposite $3+3$ up to symmetries. Section 6 gives the interpolation and corner argument; the earlier symmetric family theorem supplies the upper transfer. Section 7 gives a necessary count on interior support opposite one outlier, not a general extremizer classification beyond six. Global sharpness in unrestricted order seven onward and individual fifth singular-value moment sufficiency at $4\\pi$ remain open.
