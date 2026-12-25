# Further order-dependent Fourier work — December 25, 2026

**Scope:** written mathematical research draft with new exact algebraic certificates. The proof-critical finite replays below are fresh; this is not an independent reconstruction of the complete analytic arguments, a Lean verification, refereed publication, or an originality assessment.

Pinned Math source `070a9fe9d87603c5c366a069e56e79e34cd46905`, under `research/dynamical-recovery/`. This expanded manuscript is the updated *The fifth and sixth singular samples*; it is kept under a new descriptive public filename so both previous threshold editions remain unchanged.

| Public artifact | Original pinned filename | Exact Git blob | Bytes |
|---|---|---|---:|
| first-zeros-beyond-order-six.pdf | the-fifth-singular-sample.pdf | `fc88a5ed754ba5ed0ceb20f996b0c1f6c3eb09dd` | 484583 |
| first-zeros-beyond-order-six.tex | the-fifth-singular-sample.tex | `1555fa48330871709f4d1c92ba971c946fd45a06` | 121280 |
| odd_splits.py | odd_splits.py | `62746d7b4969bef5989f02d7b3bf011c359ae33c` | 1711 |
| ninth_split.py | ninth_split.py | `d9ff87289434555bdd1a133f0db5dfe67496fc73` | 1769 |

The other computational inputs (previous fifth/sixth order checkers) are unchanged. The cited earlier Fourier manuscripts and spectral notes are already available in the same directory; the quotient perfect-pairing construction invoked from an earlier internal Hankel completion note is explicitly reproduced in the present proof. The private note is not required for its algebraic elimination.

## Fresh exact replay

Python 3 and SymPy 1.14.0, assertions enabled; both new scripts exited 0:

```sh
python3 -B odd_splits.py
python3 -B ninth_split.py
sha256sum -c SHA256SUMS
```

For splits three, five and seven, the first script builds the signed Hankel determinant from the differential recurrence, divides out the claimed factor, obtains the rational Rayleigh enclosure, and checks strictly positive polynomial coefficients after shifts. Exact output:

```
3 3 0 positive
5 9 3 positive
7 19 8 positive
```

The second covers split nine with the improved lower Rayleigh enclosure; sixteen polynomials have strictly positive coefficients, with indices 0 through 15 and respective degrees 168, 187, 206, 225, 244, 263, 282, 301, 320, 339, 358, 377, 396, 415, 434, 453. The analytic Rayleigh bound and continuation from those sign tests remain written proof steps. These are not merely sampled signs at integer orders.

Separately, exact rational Taylor-polynomial brackets for the order-six competing local minimum evaluated the displayed trigonometric equation at 2.964 and 2.966. The signs are opposite (approximately +0.0155024954 and -0.0161725338; rigorous errors below 1.2e-12). The manuscript's monotonicity and local-extremum argument remain written proof.

The new finite replays do **not** re-run the older order-five and order-six GMP suites. See [Fifth](FIFTH-VERIFICATION.md) and [Sixth](SIXTH-VERIFICATION.md) for the unchanged earlier fresh full replays.

## What is new, and what is not

- A simple positive zero at two endpoint-supported lists is a strict local minimum in normalized shape space, with explicit first-order inward-motion cost. Competing non-global minima occur already in order six (and in later even orders); local Hessian tests alone therefore cannot enforce the global one-outlier geometry.
- With one balanced endpoint list of length 2m, even endpoint splits never vanish, while odd splits 3, 5, 7 and 9 are excluded through the one-outlier threshold (on the specified range 1 <= split <= m). The written Wronskian reduction therefore gives the first zero and the single-outlier equality cases against **arbitrary opposite knots** for even orders four through twenty. This special class does not solve unrestricted order seven or the two-arbitrary-list problem.
- The clustered-list theorems handle actual distinct knots, arbitrary close exceptions and trimmed RMS spread. If n-r entries have RMS deviation h from their mean and 1+r+nh <= b_eta sqrt(n)/log(n), nonvanishing holds for q <= (1-eta)n for all sufficiently large n. In the little-o regime, zeros with q/n tending to one force equal endpoint masses in the opposite limiting empirical law and the selected cluster toward an endpoint. Constants are qualitative; this does not handle two lists with unrestricted spread.
- For a consecutive run of m=n-r knots of spacing h spanning the normalized interval with r=o(sqrt(n)/log(n)), the arbitrary opposite list has asymptotic first-aperture lower scale pi n. The curved-contour theorem allows small proportional extensions of the run, and a distinct additive result handles reflected pairs via total phase variation. Small fixed grid-unit jitter (depending on a prescribed upper bound theta_0 < pi for qh) also suffices for nonvanishing against arbitrary opposite knots. This is not a bound for arbitrary independent displacements. The small-jitter theorem uses written signed-kernel and norm estimates rather than the finite checks above.
- The paired compression keeps the phase jointly with the compressed eigenvalues, and correlated deletion cofactors retain phase compatibility. A pair-motion differential identity reduces arbitrary displacements to a diagonal potential on intervals where the coincident-row determinant is nonzero; its energy tests also give a necessary condition at some lexicographically selected extremizers. The potential can become singular; a uniform bound or exclusion of all global competing configurations remains open.

In particular, no result here determines Q_7 for unrestricted lists, proves the all-order one-outlier conjecture, or establishes the missing ten-moment upper bound for the individual fifth singular value. The new conditional asymptotic statements refer only to the geometries and hypotheses stated in the manuscript.
