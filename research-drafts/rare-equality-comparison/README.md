# Research draft — One comparison after a rare event

**Status:** written research draft, December 24, 2026. Not a formally verified or peer-reviewed release. [PDF](one-comparison.pdf) · [LaTeX](one-comparison.tex) · [finite checks](comparison_check.py) · [verification notes](VERIFICATION.md).

The sender and receiver each know a label. The sender provides one message; the receiver answers equal, different, or declines. Every input pair must receive an answer with probability at least $p>0$, and the conditional error on answering must be at most a fixed $0<\delta<1/2$. No shared randomness or prior entanglement is allowed. Set $L=\log(1/p)$, $T=(1-\delta)/\delta$, and $r=\min(k,\lfloor d/2\rfloor)$.

- With $d\ge2$ classical message symbols, the written proof gives $\log M=(d-2)\log(1+L)+O_\delta(d)$, uniformly in $d,p$. In dimension two the exact count is two, and in dimension three $M=3L/\operatorname{arcosh}(T^2)+O_\delta(1)$.
- With Hilbert dimension $d\ge2$ and transmitted density matrix of rank at most $k$, the corresponding claim is $\log M=(\nu/2)r(d-r)L+O_\delta(dk)$, with $\nu=2$ over the complex field and $\nu=1$ over the real field. The rank constraint is on the density matrix entering the probability rule, including any unrecorded private preparation mixture; it is not a rank bound on each component of an unrestricted mixture.
- For real dimension two the exact count is $\lfloor\pi/\arctan\sqrt{(T-1)p}\rfloor$, including mixed states. The upper bound reduces the problem to a previously studied perturbed identity matrix of rank two; the draft includes an area-product argument and an attaining line construction.

The surrounding application is [One skipped bit](https://github.com/eidetic-arithmetic/finite-memory-realization/blob/404dee0be479fde99839e36761e536f2d18cb377/research-drafts/binary-one-dependent-memory/one-bit.tex). This is a **one-use comparison** problem, not a construction of a stochastic process, a bound on the cost of all its updates, or a shared-randomness communication result. In particular, the probability of the continuation used to reach the final test carries information that a final conditional comparison alone may discard.

Relevant cited earlier work: [Bhattacharjee, Theorem 5](https://arxiv.org/abs/1907.05589) on rank-two perturbed identities; [Alexander, Fradelizi, Zvavitch, Theorem 4.1 and equation (7)](https://arxiv.org/abs/1708.07914) on the polygon volume product; [Lalonde, Mande, de Wolf](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.FSTTCS.2023.32) on ordinary equality with small error. This package makes no claim of comprehensive originality verification.

Run `python3 -B comparison_check.py` for the finite code families. With NumPy installed, `python3 -B comparison_check.py --perturb` includes the optional numerical perturbation diagnostics. Check source integrity with `sha256sum -c SHA256SUMS`.
