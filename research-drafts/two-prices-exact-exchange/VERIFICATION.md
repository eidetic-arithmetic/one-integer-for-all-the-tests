# Verification record

Source revision: `bfcea39786`, folder `research/what-a-work-makes-possible`.

| Original artifact | Exact Git blob |
|---|---|
| two-prices.tex | 03231532bcec409d035d4182457309539cff6472 |
| two-prices.pdf | e90f7d20bee236a99759c5e8d31aa7c4e39f1134 |
| two_prices_check.py | a9bdc2a44a664157a71b5909726446cb535ddfed |

On 24 December 2026 the exact source checker was independently run with Python 3 (standard library), exit status 0 in approximately 1.2 seconds.

```
5612 legal boxes, 121 maximal. Covers (7,6) and (9,4).
Lower bound on size base at load rate log 4 7.230660799778121
Optimal load base at size rate log 7 4.759131157937544
125 point laws, 512 asymmetric mixtures and both limiting packings checked.
```

The finite enumeration and packing checks use exact integer/rational arithmetic; the sampled information-cost calculations use floating-point arithmetic. Reproduce with:

```sh
sha256sum -c SHA256SUMS
python3 two_prices_check.py
```

The PDF is the original compiled source artifact, not rebuilt in this sync. The proof of the asymptotic rate region and universal analytic upper bound is written mathematics; the finite diagnostics do not verify its full generality. No full Lean proof is supplied.

## Revised edition: reverse endpoint and linear segment

Pinned source revision `50a060ed22`. Earlier verification above is kept as a historical record; the earlier [public draft](https://github.com/eidetic-arithmetic/one-integer-for-all-the-tests/tree/77163504f0e11870f8c2b4c8dc5fdba2f5a8f241/research-drafts/two-prices-exact-exchange) is unchanged.

| Updated original artifact | Exact Git blob |
|---|---|
| two-prices.tex | f85ec2233c28dbc137f976aa92d65ad969d2da0e |
| two-prices.pdf | 8d7415725233beee661bb1733c2ec52528ca8a39 |
| endpoint_check.py | 8948f6704599c2f2064d31a70487f12e268eab4f |
| two_prices_check.py (unchanged) | a9bdc2a44a664157a71b5909726446cb535ddfed |

Fresh Python 3 executions of both exact checked-in scripts exited 0. The original checker reproduced all four output lines above. The new checker printed:

```
Endpoint base strictly between 8.51377736 and 8.51377737
Certified subintervals 384 upper numerator over 10^24 8512986191698899342753949
```

Its interval endpoints are integers scaled by 10^24. It checks outward-rounded enclosures and argument ranges for Taylor series with explicit tail radii, the minimizer's bracketing derivative signs and the compact parameter range. No floating-point arithmetic, numerical minimization or nonlinear solver is used by this new script. The resulting certificate covers the specific numerical inequalities in Section 5 and not the whole information-theoretic argument. Reproduce:

```sh
sha256sum -c SHA256SUMS
python3 two_prices_check.py
python3 endpoint_check.py
```

The updated PDF is copied from Math, not rebuilt here. The new theorem includes the reverse endpoint and an explicit linear portion of the boundary, not a closed-form determination of the entire curve; the intervening arc and maximal extent of the segment remain open. No fresh full Lean or independent mathematical proof audit is claimed.
