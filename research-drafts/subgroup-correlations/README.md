# Which representations survive restriction? (research draft)

[Manuscript PDF](two-correlations.pdf) · [LaTeX source](two-correlations.tex) · [Exact finite checks](two_correlations_check.py)

Jason Gray mathematics programme, December 24, 2026.

## Results and scope

Let $H$ be a closed subgroup of a compact group $G$, possibly of zero ambient Haar measure, and let a continuous complex-Hilbert-space label $x$ approximately carry multiplication under a contractive bilinear map. Use separate root-mean-square product defect allowances $\delta_G,\delta_H$ on $G,H$. The draft calls an irreducible block of degree $d$ visible when its mean-square block energy is at least $d/4$.

- **Sharp two-sided subgroup comparison.** Compare the average of the left and right autocorrelations via irreducible character coefficients on $H$. For $0<\delta_G\le1/4$, $0\le\delta_H\le1/4$, define $a_K=(1+\sqrt{1-4\delta_K})/2$ and $b_K=1-a_K$. The two directions of visible-class containment have sharp safe thresholds $\eta\le a_G^2-b_H^2$ and $\eta\le a_H^2-b_G^2$, including equality. With a common positive allowance $\delta\le1/4$ this gives the exact safe region $4\delta+\eta^2\le1$. Exact ambient multiplication implies agreement without any correlation comparison. Above product allowance $1/4$, even perfect comparison can fail.
- **One translation is insufficient without degree control.** At visible ambient degree at most $D$, the stated strict sufficient bound is $D(\eta_R+b^2)<a^2$ for a common product allowance. Its small-error leading constant is sharp at every split between correlation and product cost. Perfect one-sided comparison can fail with both product errors tending to zero as $D$ grows.
- **Unequal translation weights.** For a weight $w$ on left translation and $1-w$ on right, the sharp downward containment threshold is a four-variable infimum of the weighted coordinate cost at each permitted degree, minus $b_H^2$. The reverse threshold is unchanged. The degree-$d$ price tends to $2\sqrt{w(1-w)}(1-\delta_G)$ as $d\to\infty$. Algebraic inputs admit an algebraic optimum-value computation (no efficiency claim). An exact degree-five example gives an intermediate obstruction missed by both the scalar and limiting prices. A negative downward threshold signals failure even at perfect agreement.
- Visibility is a statement about **irreducible classes**, not independence of their $d^2$ coefficient vectors.

These are written mathematical results about approximate products and compact-group restriction, not a uniform spectral-gap theorem for a regulator, nor a Yang–Mills result. The manuscript is a self-contained Peter–Weyl/finite construction argument with sharpness examples. The exact diagonal-Walsh predecessor [A test against superpositions of characters](superpositions.pdf) ([source](superpositions.tex), the possible-pattern lemma and its diagonal-Walsh proof) is included as historical mathematical context. That earlier paper refers to other projection and graph-spectrum research outside this package; the new compact-group proof does not require those results.

## Reproduction

Run:

```sh
python3 -B two_correlations_check.py
sha256sum -c SHA256SUMS
```

A fresh replay of the exact checker completed successfully: the order-160 signed cyclic group checked all 25,600 ordered pairs, producing squared defect $2499712146415429/250000000000000000$ and weighted mass $196485281593/250000000000$; all 13 group checks, 280 rectangle comparisons, and 12 one-sided substitutions passed. [Finite receipt](FINITE-CHECKS.txt). These checks verify finite identities and examples, not every theorem or the asymptotic/semialgebraic proofs. No independent full proof audit, Lean replay, or priority claim is asserted.

## Provenance

The primary PDF, TeX, checker and cited earlier predecessor PDF/TeX are byte-identical to Math commit `d4c219b5c03968e73ec6194815822d5b3f6115b7`, all under `research/beyond-projection/`. [Source-blob map](SOURCE-BLOBS.tsv) records exact object identities and SHA-256. The original PDF and TeX were not modified. 
