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
