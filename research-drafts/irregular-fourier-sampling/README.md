# Research drafts — The first, fifth and sixth singular samples

**Status:** written, computer-assisted mathematical research draft dated December 24, 2026. Not a formally verified or peer-reviewed release.

[Manuscript PDF](the-first-singular-sample.pdf) · [LaTeX source](the-first-singular-sample.tex) · [Verification notes](VERIFICATION.md) · [Checksums](SHA256SUMS)

For two finite lists of distinct real times and frequencies, let $Q=\operatorname{diam}(a)\operatorname{diam}(b)$ and $A_{jk}=e^{ia_jb_k}$. No minimum spacing is assumed. Let $n$ be the lesser list length.

- **Sharp aperture threshold (Theorems 1.1–1.2):** if $n\ge3$, full rank holds for every such rectangular matrix through the inclusive endpoint $Q_*=2z_*\approx8.986818915818$, where $z_*$ is the first strictly positive nonzero root of $\tan z=z$. Distinct-list singular square matrices of order four occur arbitrarily close above $Q_*$. Order two alone has its first singularity at $2\pi$, order three alone at $4\pi$. For orders at least five the written certificate gives a uniform lower bound $1/100$ on the real part of the centered, two-Vandermonde-normalized orbital determinant through $Q=9$ (not a uniform lower bound on the raw determinant or least singular value).
- **Conditioning (Theorem 7.1):** for $n\ge3$ and $0<Q\le Q_*$, every singular value is comparable, with absolute constants, to the product of its ordinary consecutive monic polynomial norms divided by $(j-1)!$, multiplied by the adjacent correction-factor ratio $r_j/r_{j-1}$. Only $r_2$ and $r_4$ need correction, and they cannot both become small. The first exceptional four-point closure has a $3+1$ versus $2+2$ endpoint split, and its normalized determinant vanishes at first order in the aperture shortfall plus distance to those configurations. Full rank does not imply spacing-independent conditioning.
- **Sharp moment budget (Theorem 8.1):** given exact lengths, endpoints, and consecutive power sums, the least degree to estimate the $j$-th singular value within a constant factor (for fixed aperture and index, uniformly in sizes and spacings) is $2j-2$, except degree **four** at $j=2$ for $2\pi\le Q\le Q_*$ and degree **eight** at $j=4$ when $Q=Q_*$. Matching power sums through $2j-1$ in the exceptional cases cannot suffice. The lower examples have distinct unweighted lists after a digit-class construction; the argument is for exact moment data, not noisy finite-precision estimation.

## Continuation — The fifth singular sample

[Manuscript PDF](the-fifth-singular-sample.pdf) · [LaTeX source](the-fifth-singular-sample.tex) · [GMP certificate](five.cpp) · [Direct numerical examples](fifth_examples.py) · [Verification notes](FIFTH-VERIFICATION.md)

The new order-specific problem fixes both lists to length five. The written result is the exact sharp **infimum $Q_5=4\pi$**, unattained by distinct lists. Every square order-five matrix of the specified type is nonsingular through the inclusive threshold, and there are distinct-list singular matrices at all sufficiently close apertures above it. The only zero of the centered two-Vandermonde-normalized determinant in the closed shape space at this endpoint, up to exchange, reflection, and permutation, has $(0,0,0,0,1)$ opposite $(0,0,1/2,1,1)$. The normalized modulus is comparable to the aperture shortfall plus the distance to this configuration. The prescribed distinct perturbation has its real zero at $4\pi+10\pi h+O(h^2)$. This does not change the universal threshold $Q_*$ for all orders at least three (order four is still the first failure).

The proof uses a separate real linear functional on each of 275 interpolation boxes, rather than bounding the real part everywhere. The analytic interpolation error vanishes at the exceptional corner; integer arithmetic certifies the remaining coefficients. The manuscript also solves the one-outlier (rank-one after scalar shift), reflection-symmetric opposite-list first-zero problem **in every order** and proves local optimality of those configurations against arbitrary nearby perturbations for orders at least four. Their distinct-list upper bounds satisfy $\limsup Q_n/n\le1$; global order-specific sharpness beyond six remains open.

For arbitrary rectangles with both lengths at least five, the minimum exact consecutive-power-sum budget for the fifth exterior Hilbert–Schmidt norm or product of the top five singular values is eight for fixed $0<Q<4\pi$ and ten at $Q=4\pi$. Nine likewise do not suffice for the individual fifth singular value at the endpoint. **Sufficiency of ten for that individual value remains open.** This is not a claim of full rank at $4\pi$ in every order above five or of finite-precision recovery.

The exact cited predecessor [The first singular sample](the-first-singular-sample.tex) and [growing-aperture note](growing.md) are already in this directory, so no private-repository access is needed to follow their proofs.

Run on 64-bit Linux with GMP development headers, OpenMP and assertion-enabled compilation:

```sh
g++ -O3 -std=c++17 -fopenmp five.cpp -lgmpxx -lgmp -o /tmp/five
OMP_NUM_THREADS=4 /tmp/five
python3 -B fifth_examples.py
```

The finite test's target output is `low 102970794273171 bad 0 zeros 1`. The Python check independently evaluates numerical limiting integrals, roots for five distinct-list perturbations and the even/odd family root comparisons; it is not the integer certificate or a proof of the universal inequalities. No full Lean verification or peer review is claimed.

## Continuation — The fifth and sixth singular samples

[Updated manuscript PDF](the-fifth-and-sixth-singular-samples.pdf) · [LaTeX source](the-fifth-and-sixth-singular-samples.tex) · [Order-six GMP certificate](six.cpp) · [Exact rational bounds](six_bounds.py) · [Fresh verification receipt](SIXTH-VERIFICATION.md)

The written result is the exact sharp **infimum $Q_6=2j_{5/2,1}=11.526918393789\\ldots$**, where $j_{5/2,1}$ is the first positive zero of the Bessel function $J_{5/2}$. It is not attained by distinct lists, which therefore remain nonsingular through the inclusive endpoint. The unique first normalized zero, up to reflection, exchange and permutation, is $(0,0,0,0,0,1)$ opposite $(0,0,0,1,1,1)$. The real part and modulus are comparable to endpoint shortfall plus orbit distance. The absolute threshold is lower than the order-five $4\\pi$, and order seven is the next unrestricted problem. The manuscript also establishes a necessary reduction opposite a single outlier using Hessian inertia and Rolle's theorem: with $k$ distinct interior knot locations at the least zero, $(2k-1)\\pi\\le q_0\\le P_n$. For seven, any strict improvement in this *restricted* class must have one or two interior locations. This does not settle whether a single outlier is globally extremal.

Fresh full integer replay passed all 42 summaries, 12,275,284 final labels, one exceptional zero corner and minimum scaled margin 3199275697. Fresh exact rational checks also passed. Compile and execute with assertions enabled:

```sh
g++ -O3 -std=c++17 -fopenmp six.cpp -lgmpxx -lgmp -o /tmp/six
OMP_NUM_THREADS=4 /tmp/six
python3 -B six_bounds.py
```

The order-five PDF and TeX above are preserved byte-for-byte; the new pair is the exact updated source from the private Math repository, published under the descriptive filename here. The earlier `five.cpp` and `fifth_examples.py` remain available for its order-five sections. See the verification receipt for provenance and scope. No complete formal verification, peer review or independent proof audit is claimed.

## Continuation — Beyond order six: constrained spectra and arbitrary pair motions

[Expanded manuscript PDF](first-zeros-beyond-order-six.pdf) · [Exact LaTeX source](first-zeros-beyond-order-six.tex) · [Verification notes](FURTHER-VERIFICATION.md) · [Odd splits](odd_splits.py) · [Ninth split](ninth_split.py)

- **Balanced endpoint spectrum:** with one endpoint-balanced list of even length, the written first-zero theorem now covers arbitrary opposing knots through order twenty; odd endpoint splits three, five, seven and nine are excluded through the one-outlier threshold, and even endpoint splits do not vanish. The two new exact SymPy sign checks have passed.
- **Clustered or almost-grid spectra:** one normalized list with $n-r$ entries of RMS deviation $h$ and $r+nh=o(\sqrt n/\log n)$ has asymptotic first-aperture lower scale $n$ against an arbitrary opposite list; near this scale the opposite empirical law must approach balanced endpoint mass. A consecutive grid run spanning the interval with $o(\sqrt n/\log n)$ exceptional knots gives lower scale $\pi n$; sufficiently small fixed fractional grid jitter also preserves the lower scale against arbitrary opposite knots, under the stated aperture bound. These are analytic, geometry-restricted results.
- **Local obstructions and pair motions:** even order six has a strict competing local minimum above the global threshold; local necessary conditions do not establish the single-outlier principle. A pair-motion differential identity gives potential tests at arbitrary displacements where the diagonal determinant remains nonzero. Curved contours and signed interpolation estimates do not yet exclude two unrestricted spread spectra.

No unrestricted order-seven closure or general all-orders extremizer classification is claimed. The analytic results are written draft proofs, not finite numerical verification. The exact order-five/six editions and their prior replay evidence remain unchanged.

## Continuation — Explicit linear exclusion and sharp one-outlier comparison

[Expanded manuscript PDF](linear-exclusion-and-one-outlier.pdf) · [Exact LaTeX source](linear-exclusion-and-one-outlier.tex) · [Verification and scope](LINEAR-VERIFICATION.md)

- **Two unrestricted spectra:** for every order $n\ge2$, the centered, two-Vandermonde-normalized orbital determinant is nonzero, including confluent lists, throughout the real interval $|q|<n\sup_{r>0}r/(2\cosh(2r))$. The scalar constant is approximately $0.16568585$ and strictly exceeds $0.165$. For complex $q$, the written bound is $|q|<n/(4e)$. There is also a normalized-volume lower estimate in the stated real tube regime, $|F_n|\ge\exp(-q^2\cosh^2(2r)\min(v_x,v_y))$, where $v_x,v_y$ are empirical variances. This is a new explicit linear-scale exclusion, not the exact first zero for two unrestricted lists. The associated initial operator-norm speed bound is sharp but cannot recognize multiplicity.
- **One fixed confluent outlier against arbitrary opposite knots:** the energy identity yields $q\ge2j_{(n-1)/2,1}$ for every positive zero and equality precisely at equally populated endpoints in even order. Thus the exact one-outlier threshold holds at **every even order** without reflection symmetry of the opponent. At all sufficiently large odd orders the written result identifies the exact threshold $2b_m$ for $n=2m+1$, with $m$ copies of each endpoint and one midpoint. Here $b_m$ denotes the first positive zero in the odd symmetric reference family defined in the manuscript. The odd-order result is eventual, not an explicit certification for every odd order.
- **What remains open:** the one-outlier list is fixed in these sharp comparisons. Neither the explicit unrestricted lower bound nor the eventual sharp one-outlier result proves the universal extremizer principle for two unrestricted spectra. Unrestricted order seven and the individual fifth singular value's ten-moment sufficiency at its endpoint remain open.

These Sections on complex group heat transport and one-outlier energy are written analytic research proofs. No new finite certificate was supplied for these analytic claims. The receipt records independent exact scalar and finite matrix identities checked for the release, which do not establish the infinite-dimensional analytic estimates by themselves. The preceding manuscript editions and all their checkers and recorded replays remain unchanged.

## Continuation — Joint Fourier polynomial and phase-rank obstruction

[Expanded manuscript PDF](joint-polynomial-and-phase-rank.pdf) · [Exact LaTeX source](joint-polynomial-and-phase-rank.tex) · [Verification and notation note](PHASE-RANK-VERIFICATION.md)

Sections 20–22 continue the analytic research, with two unrestricted spectra rather than assuming a single outlier:

- **Energy and shared numerators:** a null exponential-polynomial solution at a normalized zero yields signed energy identities at every prescribed starting knot, both orientations and after exchanging the lists. The Laplace numerators change together under translation. Their contribution cannot simply be discarded, as the explicit equally spaced frequency example shows. Section 20 also gives a finite odd-order parity improvement to the Bessel lower bound in the fixed confluent one-outlier problem.
- **Selected first zero in the compactified problem:** choose a zero at the least aperture $C_n$ allowing ties, maximizing the total number of distinct locations. The written argument forces corank one, activity of repeated locations and endpoints, and a joint Hermite-reduced polynomial $C(t,u)$ whose real boundary coefficients share one scalar. The exponential can be removed to recover a coefficient-rank-one tensor. There are coupled strip-zero counts for missing coefficients and extra zeros; for a fully distinct frequency list, inactivity on the time side forces repeated nonzero frequency differences. These are necessary conditions, not a complete exclusion.
- **Every phase projection has linear rank:** the new written theorem in Section 22 asserts an absolute $\eta>0$ such that, at every such **selected** first zero of order $n\ge4$, $\operatorname{rank}_{\mathbb R}\operatorname{Im}(e^{i\theta}C)\ge\eta n$ for every $\theta$. It treats inactive coefficients and clustered lists, using a conformal disk estimate and an embedded odd-order Fourier grid. In particular one cannot discard either projected component of the joint polynomial. The proof is asymptotic and does not give a numerical value of $\eta$.
- **Still open:** these coupled rank and energy conditions do not establish the one-outlier principle for two arbitrary lists, do not prove the unrestricted order-seven threshold, and do not settle all finite odd orders even in the one-outlier problem. The earlier exact order-five and order-six results are unchanged.

The new analytic sections come with no new author-supplied finite certificate. Independent exact scalar inequalities and the Fourier grid rank estimate were checked during this release; see the [scope and notation note](PHASE-RANK-VERIFICATION.md), which also identifies a shorthand normalization in the root-only energy test. Full independent reconstruction of the analytic argument, Lean verification, peer review and priority audit are not claimed.

## Original universal-threshold proof sources and checks

The original manuscript refers to earlier internal paths. The **exact cited proof notes at commit c9ab10c50** are included locally: [The singular spectrum of an irregular Fourier rectangle](fourier.md) and [Fourier singular values at growing aperture](growing.md). The first develops the normalized determinant and volume-to-spectrum mechanism; the second details the adjacent-order comparison and growing-aperture estimates. These public copies replace the private-path citations for readers without access. The original PDF and TeX are intentionally unchanged.

The proof uses the classical orbital-integral identity of Harish-Chandra, Itzykson and Zuber; see [Olshanski, formula (12)](https://arxiv.org/html/1302.7116). It compares with [Ng and Kutz, Conjecture 1](https://arxiv.org/html/2608.14001) (generic almost-sure rank, a different scope from deterministic bounded-aperture rank), and [Novak, Theorem 1.2](https://arxiv.org/html/2203.10746) (dimension-scaled nonvanishing in the strong-coupling regime). This result concerns finite Fourier sampling matrices; it does not solve a compact-group spectral-gap problem or establish Yang–Mills mass gaps.

Install Python 3.12, python-flint 0.9, NumPy and mpmath. From this directory, run with assertions enabled:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B four_nodes.py
python3 -B cosine_moments.py
python3 -B ten_slots.py
python3 -B many_nodes.py
python3 -B moment_check.py
python3 -B aperture_check.py
python3 -B check_fourier.py
python3 -B eight_moments.py
python3 -B same_moments.py
sha256sum -c SHA256SUMS
```

The first four scripts are finite integer certificates used in the written proof; moment_check checks algebraic identities on examples. The last four include high-precision numerical diagnostics and exact moment-collision examples, not by themselves universal statements. See [verification notes](VERIFICATION.md) for the fresh replay receipt. The continuations settle orders five and six specifically. Global thresholds from order seven onward and higher-aperture conditioning remain open.

## Continuations dated 25–26 December 2026

[New research-draft guide](continuations-2026-12-26/README.md): exact real-zero characterization of moment recovery (so **ten moments suffice for the fifth singular value at its endpoint**), linear-aperture conditioning and sharp intermediate moment overhead, and a proof manuscript of the balanced-spectrum critical length conjecture for every even order, plus two-point support classification. The earlier statements that ten-moment sufficiency was open are superseded by this continuation. The unrestricted order-seven threshold and universal two-spectrum extremizer principle remain open.

## New continuation — 26 December 2026 UTC

[Orders seven and eight](orders-seven-eight-2026-12-26/README.md): exact unrestricted threshold drafts and their certificates, all-order single-outlier principle, odd midpoint, restricted order-nine/ten, exceptional clusters. **Earlier open-order-seven/eight statements are superseded; order nine onward unrestricted remains open.**

## Further dated continuation — 26 December 2026 UTC

[Exceptional Fourier knots: the fixed-interval cluster theorem](exceptional-clusters-2026-12-26/README.md): The fixed-interval cluster theorem supersedes the earlier shrinking RMS-cluster hypothesis; unrestricted order nine and spread-spread spectra remain open.
