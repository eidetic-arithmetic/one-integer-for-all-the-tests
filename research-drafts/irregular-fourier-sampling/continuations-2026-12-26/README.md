# Fourier recovery, conditioning, and balanced critical lengths

**Public research-draft release:** 26 December 2026 (UTC). Original written proofs and amendments: 25–26 December 2026 (UTC); see the exact chronology below. Source snapshot `5d4b23dea4b188169d942820a78c306b69c1e422`. These are written research manuscripts; fresh finite checks are not a full independent proof audit, formal verification, or peer review. Earlier editions at the parent directory remain untouched.

## Results

1. [Real zeros and the cost of Fourier recovery (PDF)](real-zeros-and-fourier-recovery.pdf) · [TeX](real-zeros-and-fourier-recovery.tex). At any fixed aperture Q and index j, define $Z_j(Q)$ as the maximum count with multiplicity of real zeros of a nonzero exponential polynomial on [0,1] using at most j slots (including polynomial multiplicities), frequencies in [0,Q]. Given lengths and endpoints, the written theorem identifies the sharp consecutive power-sum degree $2Z_j(Q)$ for constant-factor recovery of the individual singular value, product of leading singular values, and exterior Hilbert–Schmidt norm. In particular **ten moments suffice for the fifth singular value at $Q=4\pi$**, and nine do not. The strip bound equality is classified at integer multiples of $2\pi$ with the parity limitations stated in Section 5.
2. [Linear-aperture conditioning (PDF)](linear-aperture-conditioning.pdf) · [TeX](linear-aperture-conditioning.tex). Uniform arbitrary positive weights and clustering: the ordinary monic-norm estimate has logarithmic error $O_c(Q^2/j)$ through $Q\le cj$, for $c<0.165685\ldots$. Coupled reweighting gives relative asymptotics throughout $Q=o(j)$; at small linear aperture the adjacent ratio is bounded by $(Q/(4j))\exp(O(Q^2/j^2))$. The sharp moment-overhead asymptotic is $3Q^2/(32j)$ in the stated intermediate regime $\sqrt j\ll Q\ll j$. This is a conditioning and information result, not a sharp all-order unrestricted aperture theorem.
3. [Critical length for a balanced Fourier spectrum (PDF)](balanced-fourier-spectrum.pdf) · [TeX](balanced-fourier-spectrum.tex). The manuscript claims a proof of the Carnicer–Mainar–Peña critical length conjecture: for the real solution space of $(\partial_t^2+1)^m g=0$, the shortest interval supporting $2m$ real zeros counted with multiplicity is $j_{m-1/2,1}$; at equality one endpoint carries $2m-1$ zeros and the other one, up to reflection. This is a **balanced two-endpoint frequency spectrum** of even order, not the universal two-unrestricted-spectrum problem. For two spectra each supported on two endpoints, the continuation classifies singular apertures: one split must be balanced and the other odd, and every nonzero complex zero is simple and transcendental. Compare the cited [original conjecture](https://doi.org/10.1007/s13398-022-01365-8) and [Kounchev–Render](https://arxiv.org/abs/2505.09964). Priority and specialist review are outstanding.
4. [Updated fifth/sixth manuscript (PDF)](the-fifth-singular-sample.pdf) · [TeX](the-fifth-singular-sample.tex) · [Updated growing-aperture notes](growing.md). The new source points to the proof of ten-moment sufficiency. Earlier [exact first-zero certificates](../README.md) are retained in the preceding edition.

The unrestricted order-seven threshold and general unrestricted extremizer principle are still open. All statements above use the hypotheses and conventions of their cited manuscripts.

## Proof-source chronology

| UTC checkpoint | Source commit | Content |
|---|---|---|
| 25 Dec, 23:42:47 | `b6979b480ac0ef58c00138ccb4bc9c40d7bd0338` | real zero count, individual fifth singular value, updated fifth manuscript |
| 25 Dec, 23:55:59 | `b22b105307c7dbc797d564b0e34a6568a4235b3d` | strip equality and sharp counts |
| 26 Dec, 00:06:21 | `d694dfc486424f19533561e3ba98a7200396edc4` | linear aperture, conditioning and moment overhead |
| 26 Dec, 00:14:19 | `686daee6d6140fa8a0d16cb937834c82bfe8df47` | balanced critical length theorem |
| 26 Dec, 00:20:14 | `cf355e67340d7829b686f5e3bd5991079756118c` | two-point multiplicity classification |

The older private-path references in the TeX identify the preceding public [first-singular-sample](../the-first-singular-sample.tex), [joint-polynomial phase-rank](../joint-polynomial-and-phase-rank.tex), [Fourier rectangle notes](../fourier.md), and [growing-aperture notes](../growing.md). The present release preserves manuscript and checker bytes exactly, including the original references.

[Source identities](SOURCE-BLOBS.tsv) · [Fresh check notes](VERIFICATION.md) · [Checksums](SHA256SUMS).