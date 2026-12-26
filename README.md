# One Integer for All the Tests

This release packages the paper *One Integer for All the Tests: Common Witnesses, the Cost of the Last Missing Scalar, and the Freedom to Change the Computation* together with its standalone Lean 4.36.0 + Mathlib v4.36.0 formalization (`OneIntegerComplexity`, 49 audited declarations, zero `sorry`, zero custom axioms) and its exact Python finite-witness verification suite.

## Scope

This paper develops a shared-record and simultaneous-test lower-bound theory together with a universal-ceiling reformulation of Boolean verification. All algebraic identities, compilers, classifications, rank bounds, and structured-model lower bounds (tensor trees, read-once branching programs, and DNNFs) are proved unconditionally. Quantitative superlinear or superpolynomial lower bounds for *unrestricted* Boolean or arithmetic circuits combine those unconditional reductions with four explicitly named external inputs:

- **V** — Batched list-distinctness tensor-network volume bound (OpenAI, November 24, 2026, Theorem 2.2).
- **F** — Robust finite Fourier linear-feedback bound (OpenAI, November 24, 2026, Theorem 1.2).
- **O** — Degree-component border circuit lower bounds for directed Hamiltonian cycle and the permanent (OpenAI, November 24, 2026, Theorem 1.1).
- **E** — Complex component extraction for polynomial systems (used only at positive storage surplus $r > 0$ in Section 15; avoided at minimum width $r = 0$).

The hard unrestricted Boolean collision family lies in $\mathsf{P}$, while the universal ceiling problem is $\mathsf{NP}$-complete. This work is neither an independent proof of $\mathsf{VP} \neq \mathsf{VNP}$ nor a proof of $\mathsf{P} \neq \mathsf{NP}$.

## Headline Results

### Unconditional Results

- **Theorem A (Weighted-moment thresholds, Pfaffian signing, and fourth-moment classification):** For the row and column predicates $R, C$ on $n \times n$ bit matrices with paired-weight operator $\mathcal{W}$ and joint polynomial $J = \mathcal{W}(RC)$ projecting to $\operatorname{per}_n$:
  - Every legal answer-only integral lift recovers $J$ linearly from the first two weighted moments $A_1, A_2$ (Theorem 3.1), whereas a single coherent profinite family of idempotents over all $\mathbb{Z}/m\mathbb{Z}$ ($m \ge 2$) and all $\mathbb{Z}_p$ makes every positive moment cheap in three gates, yet cannot come from a single integer on mixed profiles (Theorem 3.2).
  - Using the permutation sign, a five-value lift in $[-8, 8]$ makes $A_1, A_2$ polynomial-size, while every five-value lift recovers $\operatorname{per}_n$ by $A_3$ (Theorem 7.1). Signing first column collisions via Pfaffian minor summation yields a six-value lift in $\{-8, -6, -3, 4, 7, 9\}$ with polynomial-size circuits for $A_1, A_2, A_3$ and mixed fourth coefficient $-1800$ (Lemma 16.1 and Theorem 16.2).
  - For every six-value lift, the first four weighted moments linearly recover $J$ unless both split cells share one fixed parity bit $R$ and opposite ternary residues $C$ (excluding $(2,4)/(4,2)$ ternary splits modulo $3$ and opposite-corner $(3,3)$ parity splits modulo $4$) and satisfy the two rational annihilator equations of Theorem 18.1. Below integer height $6$ no linear exception exists; at height $6$ the unique exception is $E_1 = (-6, -5, -2, 0, 3, 4)$, whose scaled residual deviations take values in $\{1, 3\}$. A single coefficientwise square $\odot$ always recovers $\operatorname{per}_n$ (Theorem 19.1), and every residual coloring on failed injections has complex flattening rank $2^{\Omega(n)}$ across every balanced cut of the $n^2$ raw sites (Theorem 19.4).
- **Theorem B (Universal compilers, structured exponential separations, and $2/17$ carry propagation):**
  - Any Boolean circuit $V$ of size $s$ on $r$ inputs compiles to two disjoint constant-arity tests on $O(s + r)$ bits whose joint polynomial projects with multiplicity $1$ to the accepting-input generating polynomial (Theorem 4.1), extending to $k$-test delay hierarchies (Theorem 5.1 and Proposition 5.2).
  - On a bounded-degree expander with $m = dn$ ports, every integral lift of vertex-equality mod $2$ and edge-equality mod $3$ has rational flattening rank at least $2^{\rho m}$ across every balanced cut (surviving simultaneous divisible and Frobenius-norm errors, Theorems 8.2 and 8.3), and every free BDD and DNNF deciding $R \land C$ on the independent-set variant has size $2^{\Omega(m)}$ despite linear unrestricted Boolean circuits (Theorem 9.1). Conversely, terminal cut-packing demands alone admit a universal linear-size graph (Theorem 10.2). For sequential paired-weight address queries with $b$ stored bits and $\mathbb{F}_2$-degree $D$, $b \ge (qD/e) M^{1/D}$ (Theorem 21.1).
  - Any Boolean verifier $V(x, w)$ compiles in linear work to coupled integer parity-copy paths and disjoint modulo-$3$ rows of length $L = O(s + |x| + |w|)$ whose binary solutions biject with accepting witnesses, while digit $2$ admits a fixed local linear solution (Theorem 12.1). Augmenting only the integer constraints by bounded-occurrence comparisons with private bit slack—leaving all $L$ shared positions and all modular rows unchanged—forces every common solution either to be binary everywhere or to use digit $2$ in at least $\frac{2}{17}L$ shared positions (Theorem 22.3); allowing $O(L/(1-\delta))$ extra positions achieves any fixed fraction $\delta < 1$ (Theorem 22.2).

### Conditional Results

- **Theorem C (Unrestricted Boolean circuits, quantified proofs, ordinary totals, and one-digit decoding under V):** There are explicit coupled systems of length $L = \Theta(tN)$ on $tN$ data bits whose separate constraints and unrestricted three-digit problem have linear size, yet any unrestricted Boolean circuit returning *some* binary common solution—or any solution with strictly fewer than $\frac{2}{17}L$ twos in the propagated system—requires $\Omega(tN h^\sigma)$ binary gates, with the same lower bound for factor-$< 2$ ceiling approximation and for distinct gates in three-block semantic universal-reduction quantified proofs (Theorems 12.2, 22.2, 22.3, and Proposition 12.4). For ordinary unweighted integer totals, the rational span criterion $rc \in \mathcal{L}$ characterizes survival of the $\Omega(N(\log N)^\sigma)$ bound under fixed local enlargements (Theorem 17.1 and Corollary 17.2). At modulus $3$ and minimum width $m = h = tN + 1$, an explicit triangular automorphism of $\mathbb{F}_3^h$ forces $\Omega(tN(\log N)^\sigma)$ decoding gates while one spare entry drops decoding cost to zero (Theorem 20.4).
- **Theorem D (Fourier decoding from arbitrary nonlinear records under F):** For any prime $p$, circuits $F, G$ over $\mathbb{Z}/p^2\mathbb{Z}$ on $m = h + r$ entries succeeding on at least $p^{2h-b}$ inputs yield $A \bmod p = M + B$ with $\operatorname{rank} B \le 3r + 2b$ and a linear feedback circuit of size $s + O(h + r)$ (Theorem 14.3). Hence batched Walsh decoding modulo $9$ (and every multiple of $9$) requires $\Omega(h\sqrt{\log N})$ arithmetic gates even with linear surplus $r \le \beta h / 6$, success fraction $3^{-\beta h / 4}$ in the arithmetic model (Corollary 14.4). With transcripts and success fraction $3^{-b}$, the combined condition is $3r+2a+2b\le\beta h$. At one prime digit $p$, a codimension-$u$ degree-at-most-$d$ ($1\le d < p$) discrepancy bound gives rank defect $u + (r + b)/(1 - \log_p d)$ (Theorem 20.1), with the size lower bound only when the rank defect lies within F's budget, hitting a sharp Frobenius barrier at $d = p$ where degree-$p$ functional computation reduces to formal $p$th powers (Propositions 20.2 and 20.3).
- **Theorem E (Sharp storage threshold for Hamiltonian blocks and weighted-moment alphabets under E and O):** For $k \le n^{O(1)}$ independent Hamiltonian cycle increments on $h = k(n^2 + 1)$ coordinates, width $h + k$ suffices at $O(k)$ decoding cost uniformly in precision, whereas width $h + k - 1$ forces $\exp(\Omega(L(n)))$ arithmetic decoder size at every sufficiently large modulus under **E** and **O** (Theorem 15.1 and Corollary 15.2), and without **E** at minimum width $r = 0$ via exact inverse-Taylor extraction (Proposition 15.3). Under **O**, the minimum weighted-moment alphabet sizes for the first three moments are sharply $4, 5, 6$, $A_2$ of $3R - 2C$ for the Hamiltonian verifier is $\mathsf{VNP}$-complete under one-query oracle reductions, and linear-use multilinear IPS certificates of the nilpotent system of Section 11 require $\exp(\Omega(L(n)))$ size despite polynomial-size quadratic escapes (Corollaries 4.2, 4.3, and Theorem 11.1).

## Scope and correction notice — December 24, 2026

This notice clarifies the released paper. The original PDF, LaTeX and Lean files below are unchanged.

- **D(ii), one-digit Walsh consequence:** The rank transfer in Theorem 20.1 is not an unconditional size lower bound at arbitrary surplus. At $p=3$, degree at most $2$, its Walsh consequence under F requires the explicit joint budget printed after the proof,
  $$u+\frac{r+b}{\log_3(3/2)}\le\beta h.$$
  For example, with uncharged storage and $r=h$, store $(x,Ax-x^{[2]})$, where $x^{[2]}$ denotes the coordinatewise squares. Read the first block as $x$ and add the squares to the second block to obtain $Ax$; all inputs succeed and the formal discrepancy has degree at most two, with $u=b=0$, yet decoding uses $O(h)$ gates. This does not invalidate the rank bound; the budget needed to apply F is not met.
- **D(i), two digits:** With at most $3^a$ non-arithmetic transcripts, each leaving an arithmetic decoder pair of size at most $s$, and overall success fraction at least $3^{-b}$, the rank loss bound is $3r+2a+2b$. The lower-bound inference requires this sum to be at most $\beta h$. In particular $r=\beta h/6$, $b=\beta h/4$ uses the full budget before any transcript allowance. The exact-solver tradeoff printed in D(i) is unaffected. For prime-power variants keep the fixed-prime hypothesis and the additive $O_p(h)$ size allowance.
- **Storage threshold (§15):** At widths $h<m\le h+k-1$, retain the complex component-extraction input E and the lower-bound input O. At $m=h$ the inverse-Taylor argument of Proposition 15.3 avoids E, but still uses O for the hard-block size lower bound. At $m=h+k$ there is the independent storage construction. The positive-surplus component proof is not supplied in this public edition; the stated lower bounds are eventual in the modulus for fixed parameters, not a common explicit precision threshold.
- **Theorem 8.3, determinant minor:** For a nonzero minor on row and column sets $R,C$ it is $M=I[R,C]-E[R,C]$, not necessarily $I_s-E'$. The estimate still follows from $\|I[R,C]\|_F\le\sqrt{s}$ and $\|E[R,C]\|_F\le\epsilon\sqrt r$: the geometric mean of the singular values is bounded by their quadratic mean, giving $|\det M|^{1/s}\le1+\epsilon\sqrt{r/s}$. The lower determinant estimate is unchanged. In a separator estimate taking $\log(\min c_p)$ require $\min c_p>0$, uniformly bounded below for a uniform constant loss.
- **Theorem 20.4, notation:** Let $\ell$ be the list parameter, $N=2\ell\,2^\ell$, and $H=tN+1$ the record dimension. The predicate on the first $H-1$ bits is $D_\ell^{\otimes t}$, not $D_H^{\otimes t}$. This is a subscript repair, not a change in the one-extra-entry construction.

**Lean coverage.** The published interface model is stronger than the four named external inputs as stated in the paper: V already assumes the numerical quota-to-size implication, F assumes the post-extraction rank-to-size bounds, and the moment threshold field in O assumes the three exact sizes. The E field quantifies over all finite sets satisfying the cardinality inequality (including the empty set), while the written proof chooses an inclusion-maximal dense set, extracts only omitted blocks, and allows polynomial overhead. At $r=k$ the written upper construction leaves no omitted blocks. The current interface theorems therefore certify algebraic/numerical implications under their explicit fields, not the component extraction, frozen transcript linearization, or unrestricted circuit lower bounds themselves. A faithful model would index these bounds by the actual instance, dense-set selection and extraction budget.

## Paper, Formalization, and Finite Witnesses

- **Paper:** [`papers/one-integer-for-all-the-tests/One-Integer-for-All-the-Tests.pdf`](papers/one-integer-for-all-the-tests/One-Integer-for-All-the-Tests.pdf) (source `.tex` alongside it, 52 pages).
- **Claim-by-claim proof audit:** [`papers/one-integer-for-all-the-tests/PROOF-AUDIT.md`](papers/one-integer-for-all-the-tests/PROOF-AUDIT.md) (honest `[L]`, `[L+C]`, `[L+W]`, and `[W]` map for every headline and section-level claim).
- **Lean 4.36.0 library:** [`Lean/OneIntegerComplexity.lean`](Lean/OneIntegerComplexity.lean) and modules under [`Lean/OneIntegerComplexity/`](Lean/OneIntegerComplexity/) (49 audited declarations, zero `sorry`, zero custom axioms; see [`Lean/AXIOM-AUDIT.txt`](Lean/AXIOM-AUDIT.txt)).
- **Finite witness suite:** [`scripts/check.py`](scripts/check.py) and reference output [`scripts/checks.txt`](scripts/checks.txt), checking all 2,401 four-value tables, 1,250 five-value splits, bit matrices through order $4$, compatible idempotents through modulus $500$, CRT chains, IPS identities, $K_4$ balanced cuts, AND gadgets and carries, nonlinear records modulo $9$ and $25$, Pfaffian first-repetition identities through order $6$, all 1,716 legal six-element alphabets in $[-10, 10]$, 729 ternary quadratics, address restrictions, and complement propagation cycles through length $8$.

## Verification

To verify the finite witness checks standalone:

```bash
python3 scripts/check.py | diff -u scripts/checks.txt -
```

From a clean clone of this repository (manifest, Python checks, Mathlib cache fetch, Lean build, and axiom audit):

```bash
bash scripts/verify.sh
```

Inside the parent research repository (reusing the shared Mathlib cache without downloading or rebuilding Mathlib):

```bash
bash scripts/verify.sh --shared-packages ../../tools/lean/.lake/packages
```

## Open Work and TODOs

### Open Mathematical Problems

1. **Exceptional height-6 alphabet for unrestricted arithmetic circuits:** Determine whether the two biased deviation polynomials in Theorem 18.1 for $E_1$ (values $\{1, 3\}$) or $E_2$ (values $\{-1, 3\}$)—and in particular the failed-injection coloring with $\theta \neq 1/2$—can be computed by polynomial-size unrestricted arithmetic circuits, or prove a fourth-moment circuit lower bound.
2. **Degree-3 ternary Walsh and unrestricted one-digit decoding:** Bound the arithmetic circuit complexity over $\mathbb{F}_3$ of formally computing the cubed Walsh transform $v \mapsto A(v_1^3, \ldots, v_h^3)^t$ (settling Proposition 20.3), determine whether the $\Omega(h\sqrt{\log N})$ Walsh lower bound holds modulo $3$ without degree conditions, and sharpen the $3r + 2b$ rank defect constant in Theorem 14.3.
3. **Beyond permutation signs (Hamiltonian cycle):** Characterize which verifier languages admit cheap signed weighted sums whose entrywise square recovers the unsigned acceptance indicator. Because every Hamiltonian cycle has the same permutation sign, the determinant mechanism of Section 7 does not transfer directly.
4. **Pure parity-path quota and two-block quantified proofs:** Determine whether a positive fraction of twos can be resisted using only private parity-copy equations (without the cross-path integer comparisons of Theorem 22.3), and whether a two-block quantified formula can force superlinear strategy cost without the final existential block.
5. **Actual Boolean reuse and finite precision with charged encoders:** Identify a natural obligation on unrestricted Boolean computation forcing simultaneous bounded-congestion routing (beyond the terminal cut-packing barrier of Theorem 10.2), obtain a manageable precision threshold in Corollary 15.2 when $r > 0$, and analyze shared-record decoding when encoder cost is also charged.
6. **Superpolynomial Boolean circuit lower bounds:** Because the list-distinctness family underlying **V** lies in $\mathsf{P}$, proving a superpolynomial Boolean lower bound for the universal ceiling problem requires moving beyond **V**.

### Remaining Formalization and Release TODOs

- **Deeper Lean formalization (v2):** Formalize the Ishikawa–Wakayama Pfaffian minor summation identity (Lemma 16.1), the two-error determinant minor estimate (Theorem 8.3), the expander DNNF rectangle bound (Theorem 9.1), and the repetition correction compiler (Theorem 10.1).
- **External dependency E public citation:** Update the pointer for external input **E** once the companion component-extraction paper is tagged and published with a DOI.
- **Author line confirmation and public export:** Confirm author line conventions, perform a clean-clone verification run outside the parent repository, and tag `v1.0`.

## Credit and AI Acknowledgement

Assisted by OpenAI Astra and Anthropic Claude.

---

Part of the `eidetic-arithmetic` release series.

## Related research drafts

- [How many trials reveal what one action can do?](research-drafts/anonymous-trial-complexity/README.md): adaptive versus nonadaptive recovery of partial-partition catalogues, and two-batch monotone Boolean membership bounds. Written research proof with finite diagnostic checks; no full Lean verification claimed.
- [The two prices of exact exchange can conflict](research-drafts/two-prices-exact-exchange/README.md): exact alphabet versus common-mass rate tradeoff for persistent triples, including both optimal endpoints (reverse alphabet factor 8.51377736…), an explicit linear boundary segment and the finite joint information region; written draft with a reproducible integer interval certificate.

- [Can values certify a gap?](research-drafts/interval-gap-certification/README.md): an exact interval-emptiness test from the differential point defect, sharp critical sampling cost for a truncated cubic, and the joint asymptotic price of sample count and noisy values. Written research draft with exact rational and numerical regressions; no new Lean verification.
- [How many tasks can it take to rule out a reading policy?](research-drafts/fixed-annotation-reading/README.md): finite-template fixed-annotation extremal theory, sharp asymptotic binary triple rate and exact depth-three threshold; written draft with reproducible policy checks.
- [What score survives a change of sampling law?](research-drafts/sampling-law/README.md): sharp certificates transferring finite mixtures of query-population scores to the balanced Fourier mean; one or two tests suffice, and the constant-answer excess is necessary under uniform queries. Written mathematical draft with exact rational checks.
- [What should a success say about its time?](research-drafts/sampling-law/time-of-a-success/README.md): sharp independent-trial recovery rates for fixed noisy time labels and menus with public feedback, including the penultimate carry; conditional arithmetic-clock application and fresh exact/numerical checks, written research draft.
- [One bit at every confidence](research-drafts/sampling-law/time-of-a-success/continuations/README.md): binomial minimax error and success asymptotics, deadline pause prices, efficient two-count decoding and one bit per success matching the full-timing relative error uniformly across trial counts and, with exactly one private bit between trials, also matching relative success in the joint asymptotic regime; seven written research drafts.
- [Before the question is known](research-drafts/streaming-histograms/README.md): finite decision and compiler for fixed positive analytic iid families; sharp population/action tests for arbitrary changing iid families (including zeros), and one exact future binary question forcing the earlier sufficient statistic. Written research drafts with fresh finite checks and explicitly scoped limits.
- [Which representations survive restriction?](research-drafts/subgroup-correlations/README.md): sharp two-sided compact-group autocorrelation threshold for visibility of irreducible classes under approximate multiplication, one-sided counterexamples, and exact unequal-weight optimization, with two new continuations on sharp dimension loss and the singular unit-energy regime; written research drafts with finite checks.
- [Exact prices of measuring and extrapolating](research-drafts/measurement-prices/README.md): adaptive remeasurement under a common error budget, movable-sample Chebyshev designs with exact moments, and exact finite-noise minimax prediction for finite probability mixtures. Three written research drafts with freshly replayed rational checks and numerical diagnostics; no full Lean verification.
- [Reading a decreasing weighted path](research-drafts/measurement-prices/decreasing-paths/README.md): exact fixed-list norm uncertainty, monotone site-price transition and sharp randomized two-batch recovery orders and the sharp common-cut comparison under logarithmic and inverse-power scales for decreasing paths under exact queries.
- [Fractional cover certificates](research-drafts/fractional-cover-certification/README.md): sharp fractional sum-free inequality and torus fiber criterion, bounded-degree rank-three retention lower bounds, and an ordered-matching compression theorem for approximate transversal evidence. Mathematical research drafts with reproducible finite checks and clearly labeled edited companion, no full Lean verification.
- [One comparison after a rare event](research-drafts/rare-equality-comparison/README.md): sharp rare-response equality capacities with private classical or rank-limited quantum messages, including exact real two-dimensional capacity; written research draft with fresh finite checks and numerical diagnostics, no full Lean verification.
- [The first, fifth and sixth singular samples](research-drafts/irregular-fourier-sampling/README.md): sharp universal irregular Fourier aperture for orders at least three, exact order-five threshold 4π and exact order-six threshold 11.526918393789… (both unattained on distinct lists), local degeneration and sharp power-sum budgets for singular values and the fifth exterior norm; written computer-assisted drafts with fresh replay of all supplied integer certificates and diagnostics, no full Lean verification.
- [Further Fourier first-zero theory](research-drafts/irregular-fourier-sampling/README.md#continuation--beyond-order-six-constrained-spectra-and-arbitrary-pair-motions): balanced endpoint spectrum through order twenty, sharp conditional clustered and grid-scale exclusions, strict competing local minima and pair-motion potential tests; unrestricted order seven remains open.
- [Explicit linear Fourier exclusion and sharp one-outlier comparison](research-drafts/irregular-fourier-sampling/README.md#continuation--explicit-linear-exclusion-and-sharp-one-outlier-comparison): unrestricted normalized Fourier determinant zero-free at real aperture below $0.165n$ and exact single-confluent-outlier threshold against arbitrary opposite knots in every even and all sufficiently large odd order; written analytic continuation, unrestricted order seven and general extremizer principle still open.
- [Joint Fourier polynomial and phase-rank obstruction](research-drafts/irregular-fourier-sampling/README.md#continuation--joint-fourier-polynomial-and-phase-rank-obstruction): signed energy identities, coupled numerator constraints and an absolute linear rank lower bound on every phase projection at a selected first compactified zero; written analytic continuation, universal first-zero classification remains open.
- [Fourier recovery, conditioning and balanced critical lengths](research-drafts/irregular-fourier-sampling/continuations-2026-12-26/README.md): 25–26 December 2026 written drafts; exact moment budget via real zero count, ten moments for the individual fifth value, linear-aperture relative conditioning and proof manuscript of the balanced Fourier critical length conjecture. Includes exact checker replay and numerical checks; unrestricted order seven and arbitrary spectra remain open.

## Additional dated research continuation(s) — 26 December 2026 UTC

- [Orders seven and eight and structural Fourier continuations](research-drafts/irregular-fourier-sampling/orders-seven-eight-2026-12-26/README.md): exact unrestricted thresholds, all-order single-outlier theorem, restricted higher-order progress. Prior open-order-seven/eight wording is superseded.
- [Online histograms and delayed record costs](research-drafts/streaming-histograms/online-and-delayed-2026-12-26/README.md): sharp linear and polynomial memory thresholds, deferred labels and delay asymptotics.

- [Exceptional Fourier knots, fixed-interval cluster theorem](research-drafts/irregular-fourier-sampling/exceptional-clusters-2026-12-26/README.md): sharp large-order threshold when one tightly clustered spectrum has a controlled number of exceptions; general spread-spread remains open.
- [First histogram critical window](research-drafts/streaming-histograms/first-critical-window-2026-12-26/README.md): sharp order around the $2/\pi$ threshold, with delay and a shared message.
