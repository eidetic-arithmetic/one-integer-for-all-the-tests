# Exact waiting time after one early mark

**Research draft — 25 December 2026.** [PDF](one-future-question.pdf) · [TeX](one-future-question.tex). This is a preserved new edition from Math revision `631e56fa89c5265a223d717f97750db7429e7960`; the preceding edition remains in the parent directory.

In Theorem 3.2 (Waiting bounds), with $A$ a set of $d$ distinct real scores and $s(A,t)$ the least number of common later observations needed to permit one threshold distinguishing every unequal early $t$-sum, the worst wait $S_d(t)=\sup_{|A|=d}s(A,t)$ satisfies

$$S_d(1)=\left\lfloor\frac{d-1}{2}\right\rfloor.$$

This resolves the earlier even-alphabet gap. The previously difficult case takes the four letters straddling a shortest gap together, using one suffix letter to cross their three gaps and alternating vertices on the remaining paths. The lower bound uses separated base-$B$ digits. The exact checker now independently tests the explicit strict cut (rather than searching for a successful one).

For $t\ge2$ the paper gives $(d-1)(t-1)\le S_d(t)\le\min((d-1)t-1,d(t-1))$; in particular $S_2(t)=t-1$. Equality at the lower bound in general is **open**. The numerical/exact finite search does not prove that equality. The same future-question proof retains its original scope: positive iid models and exact optimality at the final date, not a generic uniform binary asymptotic gap for vanishing probabilities.

## Replay

```sh
python3 -B completion_check.py
```

The Python sources are exact originals; assertions are required. [CHECKS.txt](CHECKS.txt) records the fresh full checker replay with all 14,898 new strict first-cut cases passing. This is finite checking, not a full independent written-proof reconstruction, Lean certification or peer review.
