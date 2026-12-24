# Reading a decreasing weighted path — two research drafts

These two mathematical manuscripts deal with exact query access to monotone path weights, not noisy statistical measurements. They follow the [two-counts path-norm argument](../../sampling-law/time-of-a-success/continuations/two-counts.pdf). The input is a symmetric zero-diagonal half-line tridiagonal operator with weights $1=a_0\ge a_1\ge\cdots\ge0$, allowing finite support. The target is the full operator norm, even when a top eigenvector is not attained. The first edge is given exactly; the remaining weights may be read at chosen locations.

- [Where to read a decreasing path (PDF)](where-to-read.pdf) · [TeX](where-to-read.tex): the stated optimal orders at hard cap $n$ are $n^{-2}$ for prefix readings, $n^{-3}$ for one fixed batch even randomized and $n^{-3}$ for deterministic feedback, and $n^{-7/2}\sqrt{\min(p,n)}$ for worst $L^p$ error with two randomized batches. At failure probability $0<\delta\le1/4$ the multiplier is $\sqrt{\min(\log(1/\delta),n)}$; the lower bounds permit unrestricted feedback. Inputs must be fixed independently of private randomness. Finite decision-tree examples do not prove these orders.
- [One cut is the worst case (PDF)](one-cut.pdf) · [TeX](one-cut.tex): write $m(x)=\cos(\pi/(x+2))$ and $m(\infty)=1$. For any fixed list of locations $0=i_0<i_1<\cdots<i_r<i_{r+1}=N$, with the terminal zero given at $N$ or $N=\infty$, the claimed exact worst absolute error for the full norm is $\max_j(m(i_{j+1})-m(i_j+1))$. The one-cut comparison is sharp; positive equality on two finite paths requires unit strings. The backward greedy rule is coordinatewise least and minimizes the cost for every nonnegative nondecreasing index-price function. For prices $j^\alpha$ on the infinite path, the theorem gives the sharp cost constant in all three regimes $0\le\alpha<2$, $\alpha=2$ (logarithmic transition), and $\alpha>2$. Unit-price fixed-list error is asymptotic to $28.0154\ldots/n^3$. Exact deterministic adaptive leading constant remains open; the fixed-list theorem cannot be used by choosing a difficult input after seeing a random list.

The relevant cited common-background lemma is supplied as a [mathematical excerpt](dependencies/common-background.tex.txt). The earlier two-counts proof is included in the separate sampling continuation. No private experiment or consultation records are part of this package.

## Reproduction

Run from this folder with NumPy and SciPy installed:
```sh
sha256sum -c SHA256SUMS
python3 -B explore.py
python3 -B check.py
python3 -B paired.py
python3 -B cut_check.py
```
Fresh runs all passed: 92,740 finite completion comparisons, 360 delay comparisons, 572 exact rational surrogate intervals (not uncertainty bounds on the unknown source), randomized two-batch development examples, 36,266 feasible-list threshold checks, 5,000 simultaneous level movements and 46,491 numerical equal-margin slope checks. The numerical greedy brackets and eigenvalue comparisons are not rigorous interval certificates. See [CHECKS.txt](CHECKS.txt) and [source provenance](SOURCE-BLOBS.tsv). These are written research proofs, not a new Lean verification or independent specialist referee report.
