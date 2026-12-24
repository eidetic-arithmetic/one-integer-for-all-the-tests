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
