# Research draft — The first singular sample

**Status:** written, computer-assisted mathematical research draft dated December 24, 2026. Not a formally verified or peer-reviewed release.

[Manuscript PDF](the-first-singular-sample.pdf) · [LaTeX source](the-first-singular-sample.tex) · [Verification notes](VERIFICATION.md) · [Checksums](SHA256SUMS)

For two finite lists of distinct real times and frequencies, let $Q=\operatorname{diam}(a)\operatorname{diam}(b)$ and $A_{jk}=e^{ia_jb_k}$. No minimum spacing is assumed. Let $n$ be the lesser list length.

- **Sharp aperture threshold (Theorems 1.1–1.2):** if $n\ge3$, full rank holds for every such rectangular matrix through the inclusive endpoint $Q_*=2z_*\approx8.986818915818$, where $z_*$ is the first strictly positive nonzero root of $\tan z=z$. Distinct-list singular square matrices of order four occur arbitrarily close above $Q_*$. Order two alone has its first singularity at $2\pi$, order three alone at $4\pi$. For orders at least five the written certificate gives a uniform lower bound $1/100$ on the real part of the centered, two-Vandermonde-normalized orbital determinant through $Q=9$ (not a uniform lower bound on the raw determinant or least singular value).
- **Conditioning (Theorem 7.1):** for $n\ge3$ and $0<Q\le Q_*$, every singular value is comparable, with absolute constants, to the product of its ordinary consecutive monic polynomial norms divided by $(j-1)!$, multiplied by the adjacent correction-factor ratio $r_j/r_{j-1}$. Only $r_2$ and $r_4$ need correction, and they cannot both become small. The first exceptional four-point closure has a $3+1$ versus $2+2$ endpoint split, and its normalized determinant vanishes at first order in the aperture shortfall plus distance to those configurations. Full rank does not imply spacing-independent conditioning.
- **Sharp moment budget (Theorem 8.1):** given exact lengths, endpoints, and consecutive power sums, the least degree to estimate the $j$-th singular value within a constant factor (for fixed aperture and index, uniformly in sizes and spacings) is $2j-2$, except degree **four** at $j=2$ for $2\pi\le Q\le Q_*$ and degree **eight** at $j=4$ when $Q=Q_*$. Matching power sums through $2j-1$ in the exceptional cases cannot suffice. The lower examples have distinct unweighted lists after a digit-class construction; the argument is for exact moment data, not noisy finite-precision estimation.

## Proof sources and checks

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

The first four scripts are finite integer certificates used in the written proof; moment_check checks algebraic identities on examples. The last four include high-precision numerical diagnostics and exact moment-collision examples, not by themselves universal statements. See [verification notes](VERIFICATION.md) for the fresh replay receipt. The manuscript's open individual-order thresholds beyond order four and higher-aperture conditioning are not settled by this package.
