# Before the question is known

**Research draft, December 25, 2026.** [Paper (PDF)](before-the-question.pdf) · [TeX](before-the-question.tex). Exact source copy with finite executable checks, not a full independent proof reconstruction, formal verification, or peer review.

## The statistical problem

An independent stream on a finite alphabet is generated from a fixed positive real-analytic family of laws on a connected open parameter set. After each mark an encoder emits one of $K\ge2$ labels and has at most $S$ private states between marks. Public transcript, clock, and known family are available without charging them against $S$. The final private state is hidden from the reader; it is disclosed only in an auxiliary exact-sum test.

For a given additive presentation of the parameter-dependent log likelihood ratios, Theorem 1.1 characterizes when one encoder can preserve the statistical uses of the full data for every future nonnegative decision problem. The finite game of covering possible sums with $K$ sets of size at most $S$ is equivalent to:

- A single deterministic encoder, unaware of the deadline, with a parameter-independent stochastic simulation dominating the full word law pointwise by a factor $1-O(n^{-1/2})$. With the deadline announced, the loss is $O(1/n)$.
- Asymptotically vanishing uniform additive loss for bounded nonnegative rewards, even if encoders may be chosen anew for each length.

If the additive test fails, one fixed local two-hypothesis decision problem (with hypotheses $\theta_*,\theta_*+v/\sqrt n$ and a fixed finite payoff menu) has a positive value gap for every encoder for all sufficiently large $n$, even with randomization and a known deadline. The argument recurs at each block using an affinity gap. This preserves uses of the experiment, not recovery of arbitrary facts about the actual realized input word.

The input to the decision algorithm is the **integer additive presentation**. It does not determine identities of arbitrary analytic functions. The global criterion fails for the smooth nonanalytic example in Section 6. For a changing family, the fixed-family obstruction does not automatically carry over.

## The algorithm and sharp examples

The code enumerates finite templates of independently translated parts, propagates the covering game by joining parts subject to difference equations, and compiles the stabilized family into an executable code. The descending-chain argument in Section 4 proves finite termination. The code is intended for small inputs; no efficient complexity bound for large template families is claimed.

- Consecutive $d$ increments on a line, $d,K\ge2$: the minimum number of states is $\lceil(d-1)/(K-1)\rceil$.
- For the full positive simplex with $d$ unrestricted marks, $u=d-K>0$, Theorem 5.1 gives at least $2u+1$ states, with equality precisely when $K\ge2u+1$.
- Three unrestricted marks and two labels: exactly four states, with the three-state first failure at length four. With probabilities proportional to $1,x,x^2$, two states suffice.

```python
from systems import Code, simplex, solve

steps = simplex(3)
assert solve(steps, 2, 3).obstruction == 4
code = Code(solve(steps, 2, 4))
public, private = code.start(), 0
for i in (0, 1, 0, 2, 1, 0):
    bit, private = code.send(public, private, steps[i])
    public = code.update(public, bit)
assert code.total(public, private) == (3, 2)
assert solve(((0,), (1,), (2,)), 2, 2).obstruction is None
```

## Additional first-rare-type experiment

The subsequent code extension reserves a distinct position for each possible first rare type while still preserving ordinary additive sums on words without a rare mark. The universal finite obstruction-depth search enumerates additional rational relations and uses the ordinary-dimension decrease. This is a separate exact game. The finite polynomial-amplitude examples check pairwise affinity losses at specified vanishing scales; they do not prove a general changing-family statistical theorem.

## Reproduction and provenance

Run from this directory with Python's standard library and assertions enabled:

```sh
sha256sum -c SHA256SUMS
python3 -B system_check.py
python3 -B first_check.py
```

Both checkers were freshly replayed from exact Git blobs. The first passed 72 independently split short games, 1,716 compiled transitions and 247,464 prefixes (including three 30,000-step streams). Four-state stabilization was verified at identical families of 46 templates, not merely equal counts. The extension passed 298 direct games, 15,625 six-mark words with three ordinary and two rare types, and all 48,828 within-cell pairs and 2,805 mandatory separations among the specified polynomial-word cases (819 words). See [CHECKS.txt](CHECKS.txt) and [SOURCE-BLOBS.tsv](SOURCE-BLOBS.tsv). These are finite tests, not independent verification of the entire asymptotic proof.

The manuscript reproduces the finite separation and deletion arguments needed in its proof; original citation URLs are preserved. The related [one-private-bit thinning model](../sampling-law/time-of-a-success/continuations/one-private-bit.pdf) concerns a different experiment with a changing population horizon, only the correct-record probability and its complement. No operational or private experimental records are part of this mathematical release.
