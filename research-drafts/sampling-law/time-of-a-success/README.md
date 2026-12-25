# What should a success say about its time?

**Research draft, December 24, 2026.** [Paper (PDF)](time-of-a-success.pdf) · [LaTeX](time-of-a-success.tex).

This manuscript studies the minimax number of independent population draws needed to recover a growing record. It is a companion to, not a replacement of, the separate mixture-score sampling-law note.

## Model and results

- Known positive rational time weights satisfy $w_1\le 1/8$ and $w_{i+1}\le\min(w_i/8,w_i^{3/2})$. The unknown counts lie on a known integer grid $0\le m_i\le L_i=\lfloor w_i/(w_{i+1}+4w_{i+2})\rfloor$. A trial chooses time independently according to these weights, succeeds with the corresponding unknown fraction, and on success emits an independent noisy label from the chosen matrix. Time itself is hidden except as specified by the observation model. Horizon $n$ is known to the decoder.
- **Fixed label (Theorem 1.1):** the exact minimal squared distance between distinct success vectors in the paper's full-population weighted norm is the smaller of a final-unit change and a legal penultimate carry. The minimax sample size is comparable up to absolute constants to its reciprocal times $\log(1/\epsilon)$, $0<\epsilon\le1/4$. The nearest-carry calculation avoids enumerating the possibly huge grid.
- **Menu design (Theorem 1.2):** with at most $B$ installed matrices and $K$ labels, optimize a partition of the dates into at most $1+B(K-1)$ intervals. Their cost is the first-to-last weight ratio, or its square root on later intervals with randomized labels. The optimal worst competitive factor is comparable to this optimum for feedback and for a fixed schedule built for specified confidence; one schedule required to serve every confidence level costs comparable to this optimum plus $H/K$. The chooser uses only public past replies, never the fresh time or hidden times from older trials.
- **Sharp fixed-multiple limits:** as $n\to\infty$, time-on-success and time-on-every-trial have distinct limiting worst error curves $2\Phi(-\sqrt c/2)$ and $2\Phi(-\sqrt c)$ when $N/S_n\to c>0$, $S_n=w_n/d_n^2$, $d_n=w_n/L_n$. Hidden time has its own scale and variance factor. The theorem's binary schedule result concerns each fixed $c$ in this limit; it is not a uniform statement for vanishing errors at arbitrary joint limits.
- **Orbit application:** the hidden-time exponent 2 and time-on-success exponent $2-1/\mu+o(1)$ are stated under the arithmetic trajectory and assumptions of HC79–80, including the cited effective Vojta input. The abstract statistical results require only the explicitly specified weight inequalities, not the arithmetic trajectory. The orbit examples are exact finite windows, not verification of the asymptotic arithmetic input.

The case where the observer chooses the trial time or the labeler remembers previous unreported times is outside these results.

## Reproduce finite checks

```sh
sha256sum -c SHA256SUMS
python3 -B check.py
python3 -B menu_check.py
python3 -B risk_check.py
```

The first two use standard-library exact rational arithmetic. The third requires NumPy and SciPy; its risk curves and large-scale calculations are floating-point diagnostics, not certificates of limiting laws. The [fresh run log](CHECKS.txt) records all three passing, including 23,895 pair differences, 7,290 decoded records, 1,538 designs, 10,922 interval partitions, 12,960 small stochastic matrices, 672 menus, 3,235 transitions, 224 synthetic transcripts and 75 numerical linear-program comparisons. Large trial counts are evaluated using distribution functions, not simulated draw by draw.

Use [clock.py](clock.py) for the fixed-label design and rational decoder and [menu.py](menu.py) for the adaptive public rule. The [orbit helper](check_orbit_record.py) is the original mathematical dependency, copied alongside the checker so its import resolves in this package. The [HC79–80](dependencies/HC79-HC80.md) and [Schur two-input testing](dependencies/schur-testing.tex.txt) excerpts give the relevant previously cited mathematics (not whole external manuscripts).

The source PDF, LaTeX and executable artifacts are preserved byte-for-byte at the recorded [Math revision](SOURCE-BLOBS.tsv). The finite and numerical regressions support implementation checks, not independent proof of the full statistical theorem or its conditional arithmetic application. No new Lean replay or independent specialist proof review is claimed. No private proof-experiment records are included.

## Further results on all confidence levels

[Seven linked mathematical drafts](continuations/README.md) develop the sharp binomial-grid minimax curve, the cost of pauses, a polynomial-bit two-count decoder, and one bit per success attaining the full-success-time relative minimax error; the latest sequel proves that exactly one private bit between trials is necessary and sufficient to preserve both probability tails in its specified asymptotic regimes. Their exact sources and current checkers are in the separate continuation folder; this earlier package remains unchanged.
