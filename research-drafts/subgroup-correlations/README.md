# Approximate multiplication, restriction and dimension loss — research drafts

[Manuscript PDF](two-correlations.pdf) · [LaTeX source](two-correlations.tex) · [Exact finite checks](two_correlations_check.py)

Jason Gray mathematics programme, December 24, 2026.

## Results and scope

Let $H$ be a closed subgroup of a compact group $G$, possibly of zero ambient Haar measure, and let a continuous complex-Hilbert-space label $x$ approximately carry multiplication under a contractive bilinear map. Use separate root-mean-square product defect allowances $\delta_G,\delta_H$ on $G,H$. The draft calls an irreducible block of degree $d$ visible when its mean-square block energy is at least $d/4$.

- **Sharp two-sided subgroup comparison.** Compare the average of the left and right autocorrelations via irreducible character coefficients on $H$. For $0<\delta_G\le1/4$, $0\le\delta_H\le1/4$, define $a_K=(1+\sqrt{1-4\delta_K})/2$ and $b_K=1-a_K$. The two directions of visible-class containment have sharp safe thresholds $\eta\le a_G^2-b_H^2$ and $\eta\le a_H^2-b_G^2$, including equality. With a common positive allowance $\delta\le1/4$ this gives the exact safe region $4\delta+\eta^2\le1$. Exact ambient multiplication implies agreement without any correlation comparison. Above product allowance $1/4$, even perfect comparison can fail.
- **One translation is insufficient without degree control.** At visible ambient degree at most $D$, the stated strict sufficient bound is $D(\eta_R+b^2)<a^2$ for a common product allowance. Its small-error leading constant is sharp at every split between correlation and product cost. Perfect one-sided comparison can fail with both product errors tending to zero as $D$ grows.
- **Unequal translation weights.** For a weight $w$ on left translation and $1-w$ on right, the sharp downward containment threshold is a four-variable infimum of the weighted coordinate cost at each permitted degree, minus $b_H^2$. The reverse threshold is unchanged. The degree-$d$ price tends to $2\sqrt{w(1-w)}(1-\delta_G)$ as $d\to\infty$. Algebraic inputs admit an algebraic optimum-value computation (no efficiency claim). An exact degree-five example gives an intermediate obstruction missed by both the scalar and limiting prices. A negative downward threshold signals failure even at perfect agreement.
- Visibility is a statement about **irreducible classes**, not independence of their $d^2$ coefficient vectors.

These are written mathematical results about approximate products and compact-group restriction, not a uniform spectral-gap theorem for a regulator, nor a Yang–Mills result. The manuscript is a self-contained Peter–Weyl/finite construction argument with sharpness examples. The exact diagonal-Walsh predecessor [A test against superpositions of characters](superpositions.pdf) ([source](superpositions.tex), the possible-pattern lemma and its diagonal-Walsh proof) is included as historical mathematical context. That earlier paper refers to other projection and graph-spectrum research outside this package; the new compact-group proof does not require those results.

## Continuations: how much does a missing dimension cost?

[How many matrix entries can disappear?](missing-entries.pdf) · [LaTeX](missing-entries.tex) · [exact checks](missing_entries_check.py)

The new written theorem treats arbitrary linear dependencies, including those mixing distinct visible irreducible blocks. A finite optimization allocates lost dimensions to blocks, with prices depending on row and column counts of deleted cells. At small squared product error, the sharp leading price of a growing loss count m in one degree-d block is 2m^(3/2)/d² with no energy cap; it can be 2m/d² across sufficiently many blocks of degree d. A fixed energy cap gamma²d, gamma>1, multiplies these large-m coefficients by 1/(1-1/gamma). The theorem has a separate near-kernel estimate with a total-energy-dependent singular-value correction. These are small-error asymptotic results with visibility and contractivity assumptions, not exact finite-degree equalities for arbitrary error.

[When the energy runs out](energy-budget.pdf) · [LaTeX](energy-budget.tex) · [exact checks](energy_budget_check.py)

At unitary energy (block energy no greater than its irreducible degree), the fixed-cap multiplier is singular. A new finite minimum J_m gives the asymptotically exact squared error J_m/D as this tends to zero, where D is the largest listed degree. A single row or column of a largest block is optimal for the finite coefficient problem at every m. The manuscript proves J_m = m + 0.83747… m^(2/3) + o(m^(2/3)); the value for one lost dimension is approximately 1.2333. Nearby caps with allowance beta on the scale of square root of the number of lost entries give a transition from a star to rectangles to a square, with the square asymptotically optimal from beta/sqrt(m) = 3(sqrt(2)-1)/2 onward. All results assume a contractive bilinear product; adding an associativity requirement remains open. This does not establish the all-real SU(3) spectral gap.

The revised restriction manuscript also makes the normalization explicit in the one-translation endpoint proof: the diagonal test lower-bounds total block energy, not directly normalized squared block amplitude. The [first public edition](https://github.com/eidetic-arithmetic/one-integer-for-all-the-tests/tree/aaa4a253dae9b84636ac0dc6e033ab63df507e0b/research-drafts/subgroup-correlations) is preserved.

## Reproduction

Run:

```sh
python3 -B two_correlations_check.py
python3 -B missing_entries_check.py
python3 -B energy_budget_check.py
sha256sum -c SHA256SUMS
```

A fresh replay of the exact checker completed successfully: the order-160 signed cyclic group checked all 25,600 ordered pairs, producing squared defect $2499712146415429/250000000000000000$ and weighted mass $196485281593/250000000000$; all 13 group checks, 280 rectangle comparisons, and 12 one-sided substitutions passed. [Finite receipt](FINITE-CHECKS.txt). These checks verify finite identities and examples, not every theorem or the asymptotic/semialgebraic proofs. No independent full proof audit, Lean replay, or priority claim is asserted.

Fresh continuation checks also pass: 4,096 patterns at three caps, four three-block allocation minima, 24 direct products; stars through 32 with 43,756 strict rational exclusions, five projected-product cases and competing partitions with three nearby allowances at 24 losses. [Continuation receipt](CONTINUATION-CHECKS.txt). No complete specialist proof audit or Lean replay is claimed.

## Provenance

The revised restriction PDF/TeX and six new continuation source artifacts are byte-identical to Math commit `1c316c8b91197e6d37ddbc6138f0a251cd32e6c4`; the unchanged checker and predecessor PDF/TeX remain pinned to Math `d4c219b5c03968e73ec6194815822d5b3f6115b7`, all under `research/beyond-projection/`. [Source-blob map](SOURCE-BLOBS.tsv) records exact object identities and SHA-256. The original PDF and TeX were not modified.
