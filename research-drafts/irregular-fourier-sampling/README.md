# Research drafts — The first and fifth singular samples

**Status:** written, computer-assisted mathematical research draft dated December 24, 2026. Not a formally verified or peer-reviewed release.

[Manuscript PDF](the-first-singular-sample.pdf) · [LaTeX source](the-first-singular-sample.tex) · [Verification notes](VERIFICATION.md) · [Checksums](SHA256SUMS)

For two finite lists of distinct real times and frequencies, let $Q=\operatorname{diam}(a)\operatorname{diam}(b)$ and $A_{jk}=e^{ia_jb_k}$. No minimum spacing is assumed. Let $n$ be the lesser list length.

- **Sharp aperture threshold (Theorems 1.1–1.2):** if $n\ge3$, full rank holds for every such rectangular matrix through the inclusive endpoint $Q_*=2z_*\approx8.986818915818$, where $z_*$ is the first strictly positive nonzero root of $\tan z=z$. Distinct-list singular square matrices of order four occur arbitrarily close above $Q_*$. Order two alone has its first singularity at $2\pi$, order three alone at $4\pi$. For orders at least five the written certificate gives a uniform lower bound $1/100$ on the real part of the centered, two-Vandermonde-normalized orbital determinant through $Q=9$ (not a uniform lower bound on the raw determinant or least singular value).
- **Conditioning (Theorem 7.1):** for $n\ge3$ and $0<Q\le Q_*$, every singular value is comparable, with absolute constants, to the product of its ordinary consecutive monic polynomial norms divided by $(j-1)!$, multiplied by the adjacent correction-factor ratio $r_j/r_{j-1}$. Only $r_2$ and $r_4$ need correction, and they cannot both become small. The first exceptional four-point closure has a $3+1$ versus $2+2$ endpoint split, and its normalized determinant vanishes at first order in the aperture shortfall plus distance to those configurations. Full rank does not imply spacing-independent conditioning.
- **Sharp moment budget (Theorem 8.1):** given exact lengths, endpoints, and consecutive power sums, the least degree to estimate the $j$-th singular value within a constant factor (for fixed aperture and index, uniformly in sizes and spacings) is $2j-2$, except degree **four** at $j=2$ for $2\pi\le Q\le Q_*$ and degree **eight** at $j=4$ when $Q=Q_*$. Matching power sums through $2j-1$ in the exceptional cases cannot suffice. The lower examples have distinct unweighted lists after a digit-class construction; the argument is for exact moment data, not noisy finite-precision estimation.

## Continuation — The fifth singular sample

[Manuscript PDF](the-fifth-singular-sample.pdf) · [LaTeX source](the-fifth-singular-sample.tex) · [GMP certificate](five.cpp) · [Direct numerical examples](fifth_examples.py) · [Verification notes](FIFTH-VERIFICATION.md)

The new order-specific problem fixes both lists to length five. The written result is the exact sharp **infimum $Q_5=4\pi$**, unattained by distinct lists. Every square order-five matrix of the specified type is nonsingular through the inclusive threshold, and there are distinct-list singular matrices at all sufficiently close apertures above it. The only zero of the centered two-Vandermonde-normalized determinant in the closed shape space at this endpoint, up to exchange, reflection, and permutation, has $(0,0,0,0,1)$ opposite $(0,0,1/2,1,1)$. The normalized modulus is comparable to the aperture shortfall plus the distance to this configuration. The prescribed distinct perturbation has its real zero at $4\pi+10\pi h+O(h^2)$. This does not change the universal threshold $Q_*$ for all orders at least three (order four is still the first failure).

The proof uses a separate real linear functional on each of 275 interpolation boxes, rather than bounding the real part everywhere. The analytic interpolation error vanishes at the exceptional corner; integer arithmetic certifies the remaining coefficients. The manuscript also solves the one-outlier (rank-one after scalar shift), reflection-symmetric opposite-list first-zero problem **in every order** and proves local optimality of those configurations against arbitrary nearby perturbations for orders at least four. Their distinct-list upper bounds satisfy $\limsup Q_n/n\le1$; global order-specific sharpness beyond five remains open, beginning with $9<Q_6\le 11.526918\ldots$.

For arbitrary rectangles with both lengths at least five, the minimum exact consecutive-power-sum budget for the fifth exterior Hilbert–Schmidt norm or product of the top five singular values is eight for fixed $0<Q<4\pi$ and ten at $Q=4\pi$. Nine likewise do not suffice for the individual fifth singular value at the endpoint. **Sufficiency of ten for that individual value remains open.** This is not a claim of full rank at $4\pi$ in every order above five or of finite-precision recovery.

The exact cited predecessor [The first singular sample](the-first-singular-sample.tex) and [growing-aperture note](growing.md) are already in this directory, so no private-repository access is needed to follow their proofs.

Run on 64-bit Linux with GMP development headers, OpenMP and assertion-enabled compilation:

```sh
g++ -O3 -std=c++17 -fopenmp five.cpp -lgmpxx -lgmp -o /tmp/five
OMP_NUM_THREADS=4 /tmp/five
python3 -B fifth_examples.py
```

The finite test's target output is `low 102970794273171 bad 0 zeros 1`. The Python check independently evaluates numerical limiting integrals, roots for five distinct-list perturbations and the even/odd family root comparisons; it is not the integer certificate or a proof of the universal inequalities. No full Lean verification or peer review is claimed.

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

The first four scripts are finite integer certificates used in the written proof; moment_check checks algebraic identities on examples. The last four include high-precision numerical diagnostics and exact moment-collision examples, not by themselves universal statements. See [verification notes](VERIFICATION.md) for the fresh replay receipt. The continuation settles order five specifically. Global thresholds from order six onward and higher-aperture conditioning remain open.
