# One bit at every confidence — six linked research drafts

These December 24, 2026 manuscripts refine the [earlier independent-population sampling paper](../README.md). All are preserved as written research drafts rather than a certified Lean or externally reviewed release. The original four papers and their executable dependencies are exact source copies. Two December 25 sequels extend them below.

- [Recovering a rare count on a binomial grid (PDF)](binomial-grids.pdf) · [TeX](binomial-grids.tex). In $N$ independent Bernoulli observations with unknown parameter $iw/L$, $0\le i\le L$, let $u=Nw$, $c=Nw/L^2$ and $z=c/L$. Along arbitrary sequences $w\to0$, $L\to\infty$, the manuscript obtains relative asymptotics of success when $u$ or $c$ stays bounded, and of error when $c\to\infty$. The last regime retains exact Chernoff information $C=C(w,w-w/L)$ and the norm $\Lambda(z)$ of the half-line path with edge weights $e^{-jz/8}$: error $2e^{-NC}(\Lambda(z)+O(w+1/L+1/c))/\sqrt{2\pi c}$. The Airy correction is meaningful in the specified smaller-error regime; the code's risk tables are numerical, not rigorous certificates.
- [How many trials can we give away? (PDF)](how-many-trials.pdf) · [TeX](how-many-trials.tex). Pause decisions use only past observations, not the current unobserved draw. At deterministic possible deadlines the decoder optimizes its error subject to relative excess $\eta$. With high confidence and $\log(1/\eta)=o(NC)$, the claimed limiting fraction observed runs from $1/4$ for one known deadline to $\sqrt2-1$ for a doubled window and tends to $1/2$ as the window expands. A separate anytime policy gives the shared-error allowance onset cost; no hostile stopping-on-error guarantee is asserted.
- [Only two counts to compare (PDF)](two-counts.pdf) · [TeX](two-counts.tex). A deterministic rule compares the two legal parameters bracketing the empirical fraction using folded path weights or short walks. For rational input it has polynomial bit cost, with worst-error ratio tending to one versus randomized minimax across all trial sizes. It does not guarantee comparable sparse-regime success (a deterministic rule of a total has zero minimum success for $N<L$). The uniform path-prefix uncertainty theorem is sharpened in the [decreasing-path continuation](../../../measurement-prices/decreasing-paths/README.md).
- [The last question (PDF)](the-last-question.pdf) · [TeX](the-last-question.tex). With known decaying weights $w_1\le1/8$, $w_{i+1}\le\min(w_i/8,w_i^{3/2})$, the same integer grid and fresh independent population draws, one adaptive bit on each success plus explicit failure status matches the worst error with all *success times* reported up to relative factor $1+o(1)$, uniformly over all $N\ge1$ as horizon $n\to\infty$. The chooser uses public history only, knows neither horizon nor stopping count nor confidence, and uses unrestricted public questions. The decoder knows $n$; it uses streaming counters and rational polynomial bit cost per update. A failure's time is not available even to the full-information comparator. The theorem concerns relative **error**, not relative probability of correct recovery when that probability tends to zero; the latter is treated in the December 25 sequels below. A counterexample addresses replacing the specified equality question by a threshold question.

## December 25 continuation: both probability tails

- [When almost every guess is wrong (PDF)](one-answer.pdf) · [TeX](one-answer.tex). In the same fixed-clock, independent population model, the manuscript gives the sharp worst fraction of full-timing minimax **success** (the probability of recovering the entire vector). For $K\ge2$ public success labels with no private memory, it proves the asymptotic worst lower limit $\min(1,(K-1)/D)^{D/2}$, with $D=3$ generally and $D=2$ under the two-window condition $i^4(i+2)^3S_iw_{i+2}\to0$ (including the arithmetic clock). Two labels thus preserve at least $1/(3\sqrt3)$ in general (sharp on some clocks) or $1/2$ on a two-window clock (sharp). Fixed schedules attain these guarantees without knowing either deadline or horizon. The matching adverse examples allow public feedback, stochastic labels and advance knowledge of both integers. Private memory with advance knowledge of the deadline/horizon recovers full success asymptotically with one bit per success. The finite decision-tree tests use average success under uniform priors on diagnostic grids, not the asymptotic minimax claim.
- [Nine bits behind a one-bit answer (PDF)](nine-bits.pdf) · [TeX](nine-bits.tex). A single deterministic instrument, independent of horizon $n$ and deadline $N$, sends one bit per success and receives explicit failure status. Its decoder knows $n,N$ and can randomize. The manuscript proves that its minimax **error** ratio to full success-time observation tends to one as $n\to\infty$ uniformly in $N\ge1$, and its minimax **success** ratio tends to one as $n,N\to\infty$ jointly. It counts batches of successes and transmits the previous histogram in the next batch; the maximum private state count between trials is 320 (nine bits), or 24 (five bits) under the two-window condition. The public transcript, counters and current success date, and computation from known weights, are outside the private state budget. No optimality claim is made for the positive state counts. The model does not observe failure dates, even with full timing; it is not a general finite-memory time-series theorem. The public, memoryless impossibility is supplied by the former paper. The least sufficient private memory remains open.

The [fixed public schedule](success_schedule.py) counts exposures without replaying long trials; [batches.py](batches.py) is the bounded-state encoder and reader. These implementations depend on the previously included `last_question.py`, `folded_rule.py` and `local_rule.py`, whose bytes are unchanged. The papers' references to private Math source revisions are preserved verbatim; the corresponding public mathematical sources are [the clock model](../time-of-a-success.tex), [binomial grids](binomial-grids.tex), [The last question](the-last-question.tex), and [When almost every guess is wrong](one-answer.tex).

### New finite checks

Run from this folder, with assertions enabled:

```sh
python3 -B answer_check.py
python3 -B schedule_check.py
python3 -B batch_check.py
```

All three were freshly replayed from the exact source contents, with exit status zero: ten small exact decision-tree games, 720 exposure replay comparisons, 4,368 complete/padded/strict-prefix messages, exact allocations at deadlines up to 20,481 bits, 7,001 exhaustive private-state transitions, 240,000 synthetic trial replays, 40 delayed-stage checks, and 5,466 exact positive histogram probability comparisons (25 equality cases, 200 failures of naive empirical imputation). The checks cover finite recursions, implementation details and the pointwise restoration inequality; they do not independently prove the full relative minimax asymptotics. No new Lean formalization or external review is claimed.

## Verification (original four-paper package)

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
