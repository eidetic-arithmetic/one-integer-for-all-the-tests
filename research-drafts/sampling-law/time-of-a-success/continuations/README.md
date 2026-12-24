# One bit at every confidence — four linked research drafts

These December 24, 2026 manuscripts refine the [earlier independent-population sampling paper](../README.md). All are preserved as written research drafts rather than a certified Lean or externally reviewed release. The four papers and their executable dependencies are exact source copies.

- [Recovering a rare count on a binomial grid (PDF)](binomial-grids.pdf) · [TeX](binomial-grids.tex). In $N$ independent Bernoulli observations with unknown parameter $iw/L$, $0\le i\le L$, let $u=Nw$, $c=Nw/L^2$ and $z=c/L$. Along arbitrary sequences $w\to0$, $L\to\infty$, the manuscript obtains relative asymptotics of success when $u$ or $c$ stays bounded, and of error when $c\to\infty$. The last regime retains exact Chernoff information $C=C(w,w-w/L)$ and the norm $\Lambda(z)$ of the half-line path with edge weights $e^{-jz/8}$: error $2e^{-NC}(\Lambda(z)+O(w+1/L+1/c))/\sqrt{2\pi c}$. The Airy correction is meaningful in the specified smaller-error regime; the code's risk tables are numerical, not rigorous certificates.
- [How many trials can we give away? (PDF)](how-many-trials.pdf) · [TeX](how-many-trials.tex). Pause decisions use only past observations, not the current unobserved draw. At deterministic possible deadlines the decoder optimizes its error subject to relative excess $\eta$. With high confidence and $\log(1/\eta)=o(NC)$, the claimed limiting fraction observed runs from $1/4$ for one known deadline to $\sqrt2-1$ for a doubled window and tends to $1/2$ as the window expands. A separate anytime policy gives the shared-error allowance onset cost; no hostile stopping-on-error guarantee is asserted.
- [Only two counts to compare (PDF)](two-counts.pdf) · [TeX](two-counts.tex). A deterministic rule compares the two legal parameters bracketing the empirical fraction using folded path weights or short walks. For rational input it has polynomial bit cost, with worst-error ratio tending to one versus randomized minimax across all trial sizes. It does not guarantee comparable sparse-regime success (a deterministic rule of a total has zero minimum success for $N<L$). The uniform path-prefix uncertainty theorem is sharpened in the [decreasing-path continuation](../../../measurement-prices/decreasing-paths/README.md).
- [The last question (PDF)](the-last-question.pdf) · [TeX](the-last-question.tex). With known decaying weights $w_1\le1/8$, $w_{i+1}\le\min(w_i/8,w_i^{3/2})$, the same integer grid and fresh independent population draws, one adaptive bit on each success plus explicit failure status matches the worst error with all *success times* reported up to relative factor $1+o(1)$, uniformly over all $N\ge1$ as horizon $n\to\infty$. The chooser uses public history only, knows neither horizon nor stopping count nor confidence, and uses unrestricted public questions. The decoder knows $n$; it uses streaming counters and rational polynomial bit cost per update. A failure's time is not available even to the full-information comparator. The theorem concerns relative **error**, not relative probability of correct recovery when that probability tends to zero; the latter is explicitly open. A counterexample addresses replacing the specified equality question by a threshold question.

## Verification

Run from this folder (NumPy and SciPy are needed):
```sh
sha256sum -c SHA256SUMS
python3 -B risk_check.py
python3 -B window_check.py
python3 -B local_check.py
python3 -B folded_check.py
python3 -B delay_check.py
```

Fresh checks all passed: 75 binomial LP comparisons; 960 exact integer overlap tests and 16,383 window-price/inverse tests; 720 local vertex and 3,324 decision checks; 522 folded-system rows and very large rational decoder fixtures; 984,460 replayed synthetic trials, 6,831 grid-gate comparisons and 1,008 ordered-total checks. Risk, large-deviation and spectral outputs include floating-point numerical diagnostics, not theorem certificates. See [CHECKS.txt](CHECKS.txt) and [source provenance](SOURCE-BLOBS.tsv). The earlier time-of-success paper remains unchanged and matches the source pin cited in these manuscripts.
