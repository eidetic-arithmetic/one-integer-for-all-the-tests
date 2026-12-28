# Two free Fourier spectra: asymptotic disk and finite stationary zeros

**Jason Gray and Nick Etz · 28 December 2026 · Research drafts with OpenAI Codex assistance.**

- [Uniform two-free disk](two-free-disks.md): claimed zero-free complex aperture |q| ≤ 0.4212n for sufficiently large n, both normalized real lists free; more generally two arbitrary complex lists in disks of radii 0.27 and 0.39 for exp(nxz).
- [Two anchors](two-anchors.md): real q ≤ 1.01n on a fixed weak neighborhood of equal endpoint masses for both lists. [Weak collapse](weak-collapse.md) rules out fixed subcritical sequences collapsing one law.
- [Deletion kernel](deletion-kernel.md), [binary continuation](binary-continuation.md), [graph variation](graph-variation.md) and [finite fibers](finite-fibers.md) give the stated inverse-graph and variation results. The two-atom continuation does not settle the general contour and phase conditions.
- [Three stationary zeros](stationary-nine.md): intervals for apertures near 17.933106, 23.936187 and 31.491164. The first is a maximum along the specified curve, the second has a splitting instability, the third is a strict local minimum under the stated normalization. All lie above the existing order-nine candidate.
- [Variance rigidity](variance-rigidity.md) addresses the permutation-standard-deviation boundary, not the unrestricted diameter question.

The unresolved asymptotic range for two free spread lists remains 0.4212 < q/n < 1. The exact finite-order thresholds from order nine onward are not settled. The five included Python checkers cover scalar inequalities, algebraic identities, and interval tests; the private guide reports successful replay (checked source through 1507e12a0). No new independent full analysis or kernel verification was performed here. Reproduce the checkers with Python; stationary-nine uses python-flint==0.9.0. Historical references to internal handoffs are retained in the exact texts but not exported; this release does not contain the held Fourier Norm Spectra archival audit.

[Exact source blob identities](SOURCE-MANIFEST.tsv). The previous [finite aperture-eleven edition](../orders-nine-ten-lower-bound-2026-12-27/README.md) is preserved.
