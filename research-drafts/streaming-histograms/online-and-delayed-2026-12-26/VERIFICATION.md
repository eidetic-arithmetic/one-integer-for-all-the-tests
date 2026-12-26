# Verification receipt — 26 December 2026 UTC

Fresh checks ran from exact supplied source, loaded in memory because the execution environment is read-only. No files in the source were edited. Results below distinguish exact arithmetic assertions from numerical diagnostics in the original scripts. Additional scripts not listed here were preserved but not freshly run. No full specialist proof audit, new Lean replay, or new PDF build.

## linear_memory.py — exit 0

```text
Perron formula checked against rational Collatz bounds in 31 sizes; 2/pi is approximately 0.636619772368.
Exact majorization verified for 89456 loop-and-edge orientations.
Direct packed-star tree checked 7195 exact finite state updates.
Sparse coincidence graphs and owner deletions checked on 2240 finite sets.
```

## online_memory.py — exit 0

```text
d=2 K=2 h=0 b=1: 2 shifts, widths (2,)
d=3 K=2 h=1 b=2: 4 shifts, widths (12, 12)
d=4 K=2 h=3 b=2: 4 shifts, widths (80, 70)
d=4 K=3 h=1 b=2: 6 shifts, widths (24, 30)
1328 updates, 3109 prefixes, 12180 delayed readouts
80 alteration comparisons
Macaulay: all 67756 nonempty families in 16 small layers
First local shadow fit, K=2, d=2 through 8: (1, 3, 10, 35, 126, 462, 1716)
First local shadow fit, K=3, d=2 through 8: (1, 1, 3, 5, 17, 28, 97)
First local shadow fit, K=4, d=2 through 8: (1, 1, 1, 3, 5, 7, 25)
Chunk bounds on 7060 targets
48 matching greedy covers
Grouping and rounding lifts: 10003 and 16152 targets
Shared record: 311040 histogram and message-prefix recoveries
```

## histogram_windows.py — exit 0

```text
780 pieces, 1676 child sets and all equal-length paths
Two-mark constant, outward rounded: 479556/10^6 < gamma_2 < 481955/10^6
```

## deletion.py — exit 0

```text
d=2, t=1: exact endpoints [1, 2, 3, 5, 8, 13, 21, 34].
d=2, t=2: exact endpoints [1, 2, 3, 4, 6, 8, 12].
d=2, t=3: exact endpoints [1, 2, 3, 4, 5, 7, 9].
d=3, t=1: exact endpoints [1, 3, 6, 14, 31, 70, 157].
d=3, t=2: exact endpoints [1, 3, 6, 10, 20, 35].
d=4, t=1: exact endpoints [1, 4, 10, 30, 85, 246].
Replayed 3331 ordinary words, plus initialized games with causal queue conversion.
Independent full-prefix oracle agrees on 28 cases with both terminal conventions.
Distinct-symbol extension, restriction, and normalized endpoint inequalities passed.
One-extra-token endpoint projection verified on short games.
```

## long_delays.py — exit 0

```text
Simplex: 4022 intermediate offsets and 27 union counts
Lattice cosets and translated box containment: 39 cases
Primitive segment brackets: 99 delays
Offset product bounds: 2520 exact schedules in dimensions 1 through 20
```

## delayed_records.py — exit 0

```text
33 finite optima, 45299 direct causal trees, 3190 compiled prefixes
d=2, K=2, N=6: [1, 2, 4, 6, 7, 7, 7]
d=3, K=2, N=5: [8, 13, 19, 21, 21]
Noisy delayed support: triangular future-disclosure test on 8 pairs
Delay rate: phase transitions and large-rho constant 2 checked at K=2,3,5
```
