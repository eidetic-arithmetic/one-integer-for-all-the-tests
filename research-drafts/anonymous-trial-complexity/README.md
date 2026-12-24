# How many trials reveal what one action can do? — research draft

Jason Gray · Incident recovery, Volume III follow-up · December 2026.

[Manuscript (PDF)](anonymous-trials.pdf) · [LaTeX](anonymous-trials.tex) · [source provenance](SOURCE-BLOBS.tsv) · [checks](checks/trials.py).

The paper considers a viable finite catalogue of live-domain partitions on $s$ named inputs, with known maximum block rank $r\ge2$ fixed while $s\to\infty$. A trial supplies one bit: can a tuple of actions, shared across every listed word in each position, keep all words alive and distinguish them? The goal is to recover the undominated partial partitions, not names, probabilities, or implementations.

Let $N=\sum_d \binom{s}{d}S(d,r)$ be the total number of rank-$r$ partial partitions and $W=\max_d\binom{s}{d}S(d,r)$ the largest domain layer. The draft proves the following leading-order trial counts at the sharp copy width:

| Model | Asymptotic cost |
|---|---:|
| All arbitrary-list trials fixed in advance | $N$ |
| Adaptive arbitrary-list trials | $W$ |
| Individual membership queries, even fully adaptive | $2W$ |
| Individual membership queries in two batches | $2W$ |

The copy width is $1+\lceil\log_2s\rceil$ for $r=2<s$ and $1+\lceil\log_r\lfloor s^2/4\rfloor\rceil$ for $3\le r<s$. The manuscript uses unrestricted offline computation and exact answers. This is a query-complexity claim, not a computational running-time bound. Its two-batch theorem also gives $(2+o(1))\binom{s}{\lfloor s/2\rfloor}$ membership tests for arbitrary monotone Boolean functions in the worst case. The precise cost of arbitrary-list testing with very few adaptive rounds remains open.

## Proof dependencies and checking

The cited Chapter 2, including the sharp copy-width theorem and tagged-demand construction, is copied exactly from its pinned source as [dependencies/inverse.tex](dependencies/inverse.tex). It is a chapter fragment, not a standalone typesetting entry point. This public copy provides the cited mathematical dependency without disclosing the full working volume. The original manuscript's private citation is preserved in the exact source.

Run from this directory:

```sh
sha256sum -c SHA256SUMS
python3 -B checks/anonymous.py
python3 -B checks/trials.py
pdflatex -interaction=nonstopmode -halt-on-error anonymous-trials.tex
pdflatex -interaction=nonstopmode -halt-on-error anonymous-trials.tex
```

The finite checks were freshly executed on the exact source in this release: 741 three-letter partition checks, 30 disjunction families comprising 40,899 individual actions and 720 mixed catalogues, and 61,018 pairs of neighbors on 3,489 vertices. These check sharp tagging examples, concrete group-disjunction realizations, and the unique-common-neighbor property used in the flow variance bound. The proof of the general two-batch theorem is a mathematical argument, not certified by these finite tests. No Lean verification or independent full proof review is claimed. This is a research draft, not a numbered release or a priority claim.
