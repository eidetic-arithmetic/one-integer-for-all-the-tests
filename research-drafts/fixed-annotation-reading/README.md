# How many tasks can it take to rule out a reading policy?

**Research draft, December 24, 2026.** This mathematical note is additional to the published paper, not a replacement.

[Manuscript PDF](fixed-pages.pdf) · [LaTeX source](fixed-pages.tex) · [Fixed-annotation checker](fixed.py) · [Cited antecedent mathematical note](adaptive.md) · [Source provenance](SOURCE-BLOBS.tsv) · [Checksums](SHA256SUMS).

In this finite decision model there are (n) pages, each task has a specified set of failing unordered (d)-sets, and each page has a fixed (q)-symbol annotation. An adaptive policy buys (d) distinct pages, learning each annotation in turn. The quantity $M(n,d,q)$ is the maximum size of an inclusion-minimal losing class of tasks: no single policy works for the entire class, but deleting any task allows a successful policy.

The manuscript gives a computable convergent finite-template characterization for the normalized large-(n) limit; at (d=3,q=2), the proposed sharp leading rate per triple is (41/9) with an exact formula on an infinite sequence of orders. The upper bound uses Reiher's clique-density theorem. When $q\ge d\ge3$, it gives the full ordered-reading count $(n)_d$ for sufficiently large (n), and an exact threshold at depth three. Its proof is not a full evaluation of higher-depth small cases. In particular the four-reading binary problem is not claimed solved.

The source PDF and TeX are identical to the manuscript snapshot from Math `3fb1ab9dc3c7f75060217d67db45e6306d1a11ce`. The bibliography's private source reference to an earlier mathematical note is available here as [adaptive.md](adaptive.md), exactly from the cited revision `32f5b1fa8b8cb6403286f0b9492f708e9355abc8`. Only those mathematical notes and their executable checks are included, not the surrounding research logs.

## Verification

Python 3.10+, standard library only; use assertions enabled:

```sh
python3 -B fixed.py
python3 -B adaptive.py
python3 -B depth.py
```

Fresh independent executions of these exact scripts returned success. The fixed checker cross-checked 855 direct policy searches; it verified the full-depth-three construction on four pages with four symbols and on 5–19 pages with three symbols, and 381, 6,055 and 64,635 pivotal tasks in the binary constructions on 9, 21 and 45 pages. Its finite designated-order examples illustrate the random alteration mechanism, not a claim of full order attainment at those sample sizes. The two earlier scripts check 6,400 policy decisions, 1,628 sharp graph constructions and all single deletions in small changing-report examples, plus a local four-cube private-word test. These finite checks are not substitutes for the written arguments, an independent proof review or Lean formalization. The paper's asymptotic, probabilistic and external clique-density inputs remain written proofs.

Compile `fixed-pages.tex` with standard LaTeX/AMS packages and repeated pdflatex passes if desired. The accompanying source and PDF match the private manuscript snapshots; the previous public release and its tags are untouched.

## Continuation: Safe exits in a fixed reading game

**Research draft, December 24, 2026.** [Manuscript PDF](safe-exits.pdf) · [LaTeX source](safe-exits.tex) · [Integer certificate checker](exits.py) · [Finite-template enumerator](profiles.py).

For binary fixed annotations and four purchases from six pages, the new written result reduces the possible maximum minimal losing family to **134 ≤ M(6,4,2) ≤ 145**, versus 300 when questions may change with the purchase history. The exact value remains open. The lower bound uses explicit masks and full deletion checks; the upper bound uses finite integer inequalities over local incidence signatures and the simultaneous supply of safe alternative third replies. The manuscript also gives an all-library-size bound, proves eleven words per four-set can be attained in the relaxed prefix template exactly for library sizes four through seven (not the same as a minimally losing real game), and bounds the limiting density between 68242/6561 and 109/10.

### Replay

Run `python3 -B exits.py` in this directory with assertions enabled, using the existing unchanged `fixed.py` and the newly included `profiles.py`. The fresh exact replay completed successfully: all 134 six-page deletions, two five-page examples (37 and 26 tasks), 2,769 triple assignments and 59,387 top covers, the 21 initial prices and maximum weighted expression 2009, maximum incidence expression 6479 over the local checks, 271 signatures with minimum star slack 0, all eleven graph orbit rows, and the seven-page construction and both eight-page obstructions. The replay supports the finite certificates, not an independent review of all mathematical reasoning or Lean formalization.

The exact PDF, TeX and checkers are identified in the updated provenance manifest. The earlier mathematical note and fixed-page paper referenced in the continuation are available alongside it; the surrounding private research operations and methodological logs are not included. The manuscript's observations on retrieval architecture describe a model and certificate conditions, not demonstrated real-world performance.

## Continuation: How many symbols preserve every reading order?

**Research draft, December 24, 2026.** [Manuscript PDF](alphabet.pdf) · [LaTeX source](alphabet.tex) · [Paired-exit checker](alphabet_check.py) · [Six-purchase certificate](six.py) · [Negative-case enumerator](insertions.py) · [Cited insertion criterion](adaptive-insertion-excerpt.md).

For all sufficiently large purchase depths $d$, uniformly over **every** library size $n\ge d+1$, the draft obtains the full ordered-task count $M(n,d,q)=(n)_d$ with an alphabet of size $q=d/\mathrm e+O(d^{2/3}(\log d)^{1/3})$, against the counting lower bound $(d!)^{1/d}$. The construction must both recover purchase orders by unique deletion and guarantee a safe next page after every unexpected reply. It uses typed pages, two candidate escape pages, spacing between repeated letters, and a probabilistic common-prefix estimate. This is a written asymptotic proof, not a measured operating characteristic of an actual retrieval system. At small depth the separate insertion criterion proves that the *limiting* threshold first drops below depth at $a(6)=5$; exact finite-library attainment at six purchases with five symbols is still open in the manuscript.

### Replay

With Python 3.10+ and assertions enabled, run:

```sh
python3 -B insertions.py
python3 -B six.py
python3 -B alphabet_check.py
```

Fresh exact-script replays passed, with the unchanged `fixed.py` and the new `insertions.py` imported. The exhaustive negative checks give 5 third levels at three symbols, none extending through four; 208 at four symbols, 180 extending through four and none through five. The positive five-symbol certificate checks all 720 sixth-level gaps (274 with one choice, 331 with two, 109 with three and six with four). The paired-exit tests check depths 2–5 including repeated page types: all (6,20), (24,120), (120,840) and (720,6720) constructed tasks are indispensable in the corresponding two library sizes; the unpaired controls exhibit strict deficits. These finite replays support the local combinatorics, not independent verification of the asymptotic proof or Lean formalization.

The exact PDF, TeX and three scripts are identified in the provenance manifest. The earlier `fixed-pages.tex` and `safe-exits.tex` are the exact cited versions already in this folder; the mathematical insertion excerpt supplies the cited later section without releasing surrounding private operations. Optional `six.py --find` requires OR-Tools and is not needed for verification. The published paper and tags are unchanged.

## Continuation: With only a few symbols, almost every word can matter

**Research draft, December 24, 2026.** [Manuscript PDF](few-symbols.pdf) · [LaTeX source](few-symbols.tex) · [Finite checker](few_symbols_check.py).

For fixed $q\ge2$ and $d$ growing, let $\lambda_q(d)$ be the large-library limit of $M(n,d,q)/\binom nd$. The written theorem shows the deficit $D_q(d)=1-\lambda_q(d)/q^d$ is $\Theta_q(1/d)$: specifically $(q-1)/(d+q-1)\le D_q(d)\le C_q/d$. The new construction supplies earlier reachable words by random chains and then uses two alternative private lines to let most remaining words survive. An independent combinatorial consequence is a pair of complementary minimal covers of the coordinate lines of some $q$-ary cube for every $q\ge2$. The manuscript gives block lengths $2^{q-2}$ for even $q$ and $2^q$ for odd $q$; the four-symbol construction has optimal length four. This yields order $q^d/d$ for the minimum size of a saturated subset of a $q$-ary grid. Exact deficit constants and minimal block lengths in general remain open.

Run `python3 -B few_symbols_check.py` (Python standard library, assertions enabled). The fresh exact-script replay passed the 648 ternary quotient checks (histogram in the paper), 256 quaternary states each with one minority direction, and all six lifts at alphabet sizes 4–9 (128, 320, 3072, 7168, 65536 and 147456 line profiles respectively). It enumerated all relative orders through length nine for four alphabets, comparing exact second moments, and recovered all 39, 81 and 173 private-path top words on six, seven and eight binary pages. These tests support the finite constructions, not an independent proof audit of the probabilistic asymptotic theorem or Lean verification.

The exact manuscript and checker are from Math `51e8f495b899a303dc483d14716b6969bb4e2136`; the cited fixed-pages and alphabet manuscripts are already present in their exact versions. The mathematical conclusions concern the extremal game, not empirical performance of a retrieval system.

## Continuation: Consistent four-reading bounds (26 December 2026)

[New mathematical research-draft collection](consistent-four-reading-2026-12-26/README.md). The normalized limit lies strictly between **10.610899683** and **10.668222366**, and the upper bound has finite correction 2.642/(n−3). The primary rounded integer certificate and recursive eight-group lower verifier both passed a fresh exact replay. This narrows, rather than resolves, the unrestricted problem; the six-page question remains separate.
