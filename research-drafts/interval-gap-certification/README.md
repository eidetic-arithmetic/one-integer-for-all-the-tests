# Can values certify a gap?

Research draft, 24 December 2026. A companion to the shared-record and observation-cost program. [Manuscript (PDF)](intervals.pdf) · [LaTeX](intervals.tex) · [Supporting finite-difference argument](finite-difference.md) · [Source provenance](SOURCE-BLOBS.tsv) · [Verification](VERIFICATION.md).

## Results and scope

The manuscript gives a finite-sampling criterion for deciding whether a nonnegative measure puts zero mass in an open interval, under a continuous kernel whose restrictions to the two half-lines are exponential polynomials. Let $P(D)$ be the least common differential annihilator of the two formulas and define the join defect $P(D)K=Q(D)\delta_0$. Keep common factors. The theorem states that a nonzero nonnegative solution of $Q(D)q=0$ on the closed interval gives indistinguishable positive measures even for the entire observed curve; in the absence of one, a finite linear combination of exact values gives a strict interior test. Finite observations need not make unspecified real inputs computable.

For the truncated cubic $K(s)=s_++s_+^3/6$, the manuscript obtains the exact feasibility threshold $L>\pi$ and the sharp asymptotic count
$$
\sqrt{\delta}\,n(\pi+\delta)\longrightarrow C_*=\frac{1}{\sqrt{12}}\left(\int_0^\pi \sin^{2/3}x\,dx\right)^{3/2}=0.968116\ldots .
$$
A particular noise theorem assumes a fixed mass floor $\beta>0$ on the core $[\alpha,L-\alpha]$, $0<\alpha<\pi/2$, with arbitrary additional mass and no upper bound. For deterministic strategies with $N\sqrt\delta\to c\in(0,\infty]$, the asymptotic supremal per-value absolute error, divided by $\delta^3$, is
$$
\frac{\beta}{768\cos\alpha}(1-C_*^2/c^2)_+^3.
$$
The upper bound permits adaptive reading. Predetermined locations attain the leading lower bound. Sample locations and cancellation weights are exact; rounded coefficients are not certified under unbounded exterior mass. The numerical mesh is an illustration, not a certified set of sample locations or coefficients.

The earlier cited finite-difference result uses $K_n(s)=e^s$ for $s\le0$ and its degree $n$ Taylor polynomial for $s>0$, where $n\ge2$. A $k$-atom law has a certificate of at most $(n+3)(k+1)$ exact scalar values against arbitrary positive competitors in that model; the search count is not uniformly bounded without geometric information. The supporting excerpt reproduces the mathematical argument, excluding its private protocol reference; the original private-archive citation in the manuscript is preserved as provenance.

Written research proofs, not a new Lean verification or independent specialist review. All finite regression checks described in [Verification](VERIFICATION.md) passed, but numerical evidence does not establish the general theorems.
