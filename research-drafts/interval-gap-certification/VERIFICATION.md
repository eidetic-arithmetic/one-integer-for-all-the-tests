# Verification

Run Python 3 with NumPy and SciPy installed, from this folder:

```sh
python3 -B check.py
python3 -B noise.py
sha256sum -c SHA256SUMS
```

Fresh reproduction completed on 24 December 2026. `join.py` and `noise.py` are exact originals. The public `check.py` retains the exact point-defect regression assertions and the two numerical routines unchanged; it removes the private transcript and packet-size assertions, substitutes the explicit two-piece kernel fixture, and has a revised module header. No private reader responses, experiment logs, or protocol files are distributed here. The exact `intervals.tex` and original compiled PDF are provided as-is, with the mathematical supporting excerpt. No new PDF compilation or Lean replay was performed. The tests establish only their stated finite calculations. The 195-location full-curve comparisons, mesh eigenvalue checks, cubic extrema, moment cancellation and tolerance calculations are floating point; the defect identities in `check.py` are exact rational arithmetic.

Fresh program output:

```text
Point defect identities checked.
Three full-curve pairs checked at 195 locations, including endpoints.
Asymptotic constants, uniform and graded 1.1366301927243057 0.9681163516920575
  6 spans: 1.138404 and 1.008214
 12 spans: 1.137107 and 0.987791
 24 spans: 1.136751 and 0.978006
 48 spans: 1.136661 and 0.973098
 96 spans: 1.136638 and 0.970620
23 readings at delta=.05, tolerance 1.546267865e-07
c=1.25, predicted scaled tolerance 0.0001179930212
   37 readings, delta=0.00152588, scaled 0.0001005618331
  133 readings, delta=9.53674e-05, scaled 0.0001141432007
  517 readings, delta=5.96046e-06, scaled 0.0001166154606
 2053 readings, delta=3.72529e-07, scaled 0.0001177247198
c=1.75, predicted scaled tolerance 0.0006153978966
   37 readings, delta=0.00299072, scaled 0.0005521785183
  133 readings, delta=0.00018692, scaled 0.0006028049369
  517 readings, delta=1.16825e-05, scaled 0.0006101047274
 2053 readings, delta=7.30157e-07, scaled 0.000614474765
c=3, predicted scaled tolerance 0.001323963307
   37 readings, delta=0.00878906, scaled 0.00120698472
  133 readings, delta=0.000549316, scaled 0.001301868361
  517 readings, delta=3.43323e-05, scaled 0.001313828204
 2053 readings, delta=2.14577e-06, scaled 0.001322291983
```
