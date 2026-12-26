# Statistical streaming and future decisions

**Research drafts, December 25, 2026.** [Paper (PDF)](before-the-question.pdf) · [TeX](before-the-question.tex). Exact source copy with finite executable checks, not a full independent proof reconstruction, formal verification, or peer review.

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

## Three continuations on population count, action count, and one future question

These are exact written research-draft manuscripts, not full independent proof reconstructions or formal verification. Their claims concern different regimes; in particular an exact binary decision forcing a sufficient record at a fixed date should not be confused with a uniform positive asymptotic binary gap for laws approaching zero.

| Manuscript | Main statement and boundary |
|---|---|
| [How many populations reveal a lost decision? (PDF)](how-many-populations.pdf) · [TeX](how-many-populations.tex) | For arbitrary changing sets of iid laws on $d$ marks, including zero probabilities, the proposed criterion is that testing bounded decisions on at most $d$ populations with tailored encoders suffices for a common deterministic encoder and stochastic decoder preserving all later nonnegative rewards pointwise to vanishing relative loss. The population count is sharp. The first failure has a bounded local block length depending only on the alphabet and budgets $K,S$; for four marks, two labels and four states the sharp bound is five. It does **not** assume the set of local limits of an arbitrary varying family is decidable. |
| [How many actions reveal a lost decision? (PDF)](how-many-actions.pdf) · [TeX](how-many-actions.tex) | Sharp square test: at most $d$ populations with uniform priors and at most $d$ actions suffice to detect failure of asymptotic preservation; each bound is separately sharp. In models uniformly away from zero, two actions suffice. The sparse identity-guessing example gives the exact finite optimum for $K<d\le1+K(K-1)$, no private memory, and the stated common rare-hit law; outside that range the simple counting upper bound can fail to be attained. |
| [One future question (PDF)](one-future-question.pdf) · [TeX](one-future-question.tex) | For strictly positive iid laws and a fixed prefix length $t$, one prior on at most $d$ laws and the single ordinary question at total length $dt$ (“was it population zero?”) force retention of the complete likelihood-ratio sufficient statistic at $t$ if answers are exactly optimal after **every** history. The common suffix may depend on the two histories compared; prior and final date do not. The finite waiting-time bounds and exact search are separate from the asymptotic theorem; extra actions in the latter arise only from active bounded-rate classes with zeros in their limiting rates. No uniform margin is claimed for arbitrary positive laws or a general binary asymptotic gap when rates approach zero. |

The population paper uses the earlier finite game and checker sources already included here. In the varying-law setting, its local-limit criterion distinguishes ordinary additive information from first rare types with reserved memory. The actions paper reduces all decision tests to a fixed small reward menu through an early collision and later observation near a decision tie. The future-question paper instead uses the reciprocal inequality: completing either history to a common count vector gives likelihood ratios $u$ or $1/u$ for the other history. Their weighted arithmetic mean is strictly above one whenever they differ. One prior makes the same test work across the finite box.

### New reproducibility checks

Run, in addition to the existing checks:

```sh
python3 -B star.py
python3 -B completion_check.py
```

Fresh exact-source replay with assertions enabled passed 14 direct feedback calculations and 20 sharp finite cases, including the independent first failure of the counting bound at three trials for $d=4,K=2,r=1/n$. The completion checker compared 462 pairs (418 strictly separated, 44 proportional), 728 ordered-suffix cases, 46,215 finite integer-score lists and 26,300 seeded random draws. See [CONTINUATION-CHECKS.txt](CONTINUATION-CHECKS.txt). These tests establish the stated finite cases, not the asymptotic proofs or all waiting-time bounds. Earlier [CHECKS.txt](CHECKS.txt) records the prior independent finite-game replay.

Exact source files and provenance are listed in [SOURCE-BLOBS.tsv](SOURCE-BLOBS.tsv); original in-manuscript source citations are preserved, some of those point to the private Math archive while essential manuscript and checker dependencies for this release reside here. No raw reader/operational experiments are included. No new Lean or peer-review claim.

## Waiting-time refinement

[Exact waiting time after one early mark](waiting-time/README.md) · [Updated paper (PDF)](waiting-time/one-future-question.pdf) · [TeX](waiting-time/one-future-question.tex). Theorem 3.2 now proves $S_d(1)=\lfloor(d-1)/2\rfloor$ for all $d\ge2$, resolving the earlier even-alphabet gap by treating the four middle letters jointly. For $t\ge2$, the general gap between $(d-1)(t-1)$ and $\min((d-1)t-1,d(t-1))$ remains open. The renewed exact-source checker passed 14,898 strict first-cut cases in addition to the earlier 462 prior pairs, 728 ordered suffix checks, 46,215 finite lists and 26,300 seeded draws. No generic uniform binary asymptotic gap or full independent proof/Lean claim. Earlier edition and checker files above are unchanged.

## New continuation — 26 December 2026 UTC

[Online and delayed record costs](online-and-delayed-2026-12-26/README.md): sharp linear threshold, finite deletion-game polynomial classes, pending labels, and the shape/lattice constant. Waiting-time drafts are unchanged.

## Further dated continuation — 26 December 2026 UTC

[The first critical window for a histogram](first-critical-window-2026-12-26/README.md): The first critical window is now addressed; later critical windows and the exact multiplicative constants remain open. No waiting-time supplement is changed.
