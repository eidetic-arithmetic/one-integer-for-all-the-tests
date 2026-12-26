# Finite verification

From this folder (Python 3.10+, assertions enabled; NumPy needed for upper certificates, SymPy for the independent perfect-color checker):

```sh
python3 -B proof-discovery/eight.py
OPENBLAS_NUM_THREADS=1 python3 -B proof-discovery/unrestricted.py
```

Fresh independent execution of the exact source functions in memory (unchanged code, original JSON data, no filesystem writes) passed both primary tests. The lower result was

```
2478706166013970901909180459/233600000000000000000000000
```

The unrestricted upper checker tested all 32,768 six-vertex graphs up to their labeled orbits and 15,201 triple-mask assignments; output was

```
Graph margins [6340401360000000000, 1029041856000000000, 3959364816000000000]
All assignments 15201 coefficient minima [0, 6486994441000740, 294331247514428400, 2951124986614698000]
Upper bound 640093341904448167/60000000000000000 + 1321/500 /(n-3)
```

The other original certificates and independent implementations are present, but a new full replay of `unrestricted_check.py`, `tripartite_check.py`, `perfect_check.py`, or the C++ nine-page enumeration was not performed this release. See their notes for reported source results. Run them from the package root if desired; `nine.py` requires a C++ compiler. The proofs, probability arguments and scope conditions remain written; these checks do not independently audit the entire argument or formalize it in Lean.
