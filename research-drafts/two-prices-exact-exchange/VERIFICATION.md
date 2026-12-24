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
