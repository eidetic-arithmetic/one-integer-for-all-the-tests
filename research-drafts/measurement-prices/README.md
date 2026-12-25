# Exact prices of measuring and extrapolating — research drafts

Three related manuscripts dated 24 December 2026 by the Jason Gray mathematics programme. The PDFs, LaTeX and Python checks are exact source copies. They treat deterministic worst-case observation problems, not statistical noise, and the hypotheses differ.

## 1. Which reading should be repeated?

[PDF](which-reading.pdf) · [LaTeX](which-reading.tex) · [adaptive estimator](remeasure.py) · [checks](remeasure_check.py)

For a fixed unknown real vector with positive target weights $w_i$, reading coordinate $i$ costs $c_i>0$, and ordinary readings have absolute error at most $r_i$, except for at most $e$ arbitrarily wrong replies in the **entire** experiment. The clean minimax error of the weighted sum is $B=\sum_i w_i r_i$.

With unit costs, exactly $(e+1)d+e$ adaptive readings suffice for clean accuracy (and fewer cannot guarantee even finite error), compared with $(2e+1)d$ fixed readings. For arbitrary costs ordered decreasingly, permitted excess $s\ge0$, $b_i=w_i r_i$, $D=\max_i(c_i-\sum_{j>i} c_j)$, and $H(s)=\max(\{c_i:b_i>s\}\cup\{0\})$, the stated exact adaptive cost is $(e+1)\sum_i c_i+e\max(D,H(s))$. For example, prices 11,7,4,2, contributions 1,2,4,8 and two arbitrary replies give adaptive costs 94,86,80,76 as the excess reaches 0,1,2,4; a fixed schedule costs 120. An adaptive updated order-statistic spread selects the next coordinate.

The guarantee assumes a single fixed vector and shared bound on corrupt **replies**, not changing signals, stochastic independence, or a faulty sensor that can repeatedly corrupt answers. Rational inputs admit a polynomial dynamic program for the target range.

## 2. Where to read a decaying signal

[PDF](movable-samples.pdf) · [LaTeX](movable-samples.tex) · [checks](movable_check.py)

Here the unknown is a real exponential sum with nonnegative decay rates (possibly confluent), order at most $m$. The first $q<2m$ derivatives at zero are supplied exactly, starting with the signal value; the target is a positive weighted future integral supported strictly after the observation interval. For $r=2m-q$ the theory compares extrapolation with polynomial interpolation in $t^q\operatorname{Poly}_{<r}$.

For a fixed list of samples, worst error is the largest polynomial extremal error after deleting up to $2e$ readings. With freely movable readings on [0,1] and common tolerance, the sharp clean accuracy is determined by the $r$ Chebyshev alternation contacts. Repeated measurements at these contacts attain it with $(e+1)r+e$ adaptive readings or $(2e+1)r$ fixed readings, and no cheaper unit-cost rule achieves it. The manuscript also gives unequal-price expressions.

The unrestricted exact lower bound permits arbitrarily large total mass, even for positive mixtures. For mass-one mixtures, this manuscript gives the corresponding **small-noise limiting coefficient and sharp prices for that coefficient**, not an exact finite-noise formula. The theorem's minimax observation strategy is not a claim of efficient nonlinear estimation. The older arithmetic separated-time argument is cited as a comparison; [the relevant excerpt](dependencies/separated-proof-excerpt.tex.txt) is supplied with its explicit hypotheses and is **not** claimed independently checked or needed as a new theorem.

## 3. The two alternations in prediction

[PDF](probability-futures.pdf) · [LaTeX](probability-futures.tex) · [numerical diagnostics](probability_check.py)

For probability mixtures of at most $m$ nonnegative decay rates with $1\le q<2m$ known moments (including mass one), this manuscript gives the **exact finite-noise minimax formula** for a real positive future target. The worst case ranges over supplied moment data. The signed extremal problem uses at most $2m$ atoms, total variation at most one, and zero known moments, with observations bounded by the noise on the full interval.

A matching dual minimum is over no more than $2m-q$ clean times, so a finite set of chosen times matches the whole noisy interval. Two certificate types are given: a globally bounded residual, or an alternating residual on a finite list of rates. The latter may be unbounded outside the list but still controls all admissible sparse competitors. In particular the certificate is **not** a bound on arbitrary signed measures with more atoms. Fixed or adaptive repetitions deal with the shared arbitrary-error count. When the noise is at least 1/2 the risk equals half the total future weighting, with no readings required.

At sufficiently small positive noise the manuscript characterizes the unique extremal signed measure, Chebyshev limiting rates, site and mass asymptotics, next-order correction, and exact minimum reading counts for attaining this risk. No polynomial bit-time claim is made for selecting the optimal times or certificates. The exact transition to a shorter optimal list as noise grows, and the cost of computing a guaranteed center, remain open.

## Reproduction and status

```sh
python3 -B remeasure_check.py
python3 -B movable_check.py
python3 -m pip install mpmath==1.3.0
python3 -B probability_check.py
sha256sum -c SHA256SUMS
```

Fresh independent execution of the exact pinned source scripts passed:
- Remeasure: 4,320 terminal records checked against all deletion masks, 11,130 price comparisons against every order, 5,000 mixed price/allowance cases, 200 additional deletion checks, and 10,000 shared synthetic inputs with failure counts 0/172/172 for updated/frozen/untrimmed policies.
- Movable samples: 1,080 rational cardinal inequalities, 257 exact primal/dual comparisons and 340 rational corner certificates.
- Probability futures: 21 high-precision numerical experiments at 80 decimal digits, 1,836 signed-spectrum comparisons, and all 21 extra-atom counterchecks. These are **numerical diagnostics**, not rigorous interval certificates or full proof verification.

See [raw fresh checker output](VERIFICATION.txt), [source provenance](SOURCE-BLOBS.tsv), and [SHA256SUMS](SHA256SUMS). The complete analytic proofs are written research drafts and are not claimed independently reviewed, fully formalized in Lean, or established by the executable checks. All ten original source artifacts match Math pin `c3f05bceb1d34095b79faf46e23fab05b0807e17`. The contextual excerpt is pinned to the earlier cited source. The underlying published One Integer paper and its Lean scope are unchanged.

## Decreasing weighted paths

[Three further research drafts](decreasing-paths/README.md) give the exact fixed-list norm uncertainty and optimal arbitrary nondecreasing index-price placement, sharp fixed, deterministic adaptive, and randomized two-batch orders, and the sharp transformed-scale common-cut constants from reciprocal to linear. This is a different exact-query model, with its own source and numerical checks.
