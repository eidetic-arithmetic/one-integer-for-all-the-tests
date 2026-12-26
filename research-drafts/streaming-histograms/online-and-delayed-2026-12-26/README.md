# Online histograms and the arithmetic of delayed records

**Research draft, Jason Gray and collaborators (assisted by OpenAI Astra, Sol and Luna where attributed in the original manuscripts).** Public archival release: **26 December 2026 UTC**. Exact source snapshot: [14d4cf83792073c86fa94f1c0b28b3d5bb182447](https://github.com/Jason1649/Math/tree/14d4cf83792073c86fa94f1c0b28b3d5bb182447). The original manuscript/source attribution and dates are preserved. The source checkpoints for the new mathematical work are:
- many-marks.tex: 2026-12-26T02:02:11Z — [2cbb398f87](https://github.com/Jason1649/Math/commit/2cbb398f875a8e2a7fbb0c2042e80d1891697279)
- linear-memory.tex: 2026-12-26T02:17:47Z — [87f77ced67](https://github.com/Jason1649/Math/commit/87f77ced67418a71d31fd0d2877e6696874bbf65)
- polynomial-memory.tex: 2026-12-26T02:17:47Z — [87f77ced67](https://github.com/Jason1649/Math/commit/87f77ced67418a71d31fd0d2877e6696874bbf65)
- labels-in-advance.tex: 2026-12-26T01:23:45Z — [9b557ded5e](https://github.com/Jason1649/Math/commit/9b557ded5e32287c543e94abdf599b01f1e5839e)
- long-delays.tex: 2026-12-26T01:38:41Z — [448a1d7b27](https://github.com/Jason1649/Math/commit/448a1d7b27472a840462a86bf9d3e0451776d97a)

## Results and boundaries

These are exact online and delayed-record manuscripts, not the explicitly private waiting-time supplement.

- [Many marks and few public labels](many-marks.pdf): uniform logarithmic online memory costs and shared public records; public-bit case (4^{d+o(d)}) private states.
- [Linear memory](linear-memory.pdf): sharp asymptotic threshold (2/\pi) separating the linear-memory regime from its failure when (K/d\to c), away from equality.
- [Polynomial memory](polynomial-memory.pdf): sharp polynomial exponents away from the finite deletion-game threshold boundaries; these quantify how many unreported marks must be kept.
- [Labels in advance](labels-in-advance.pdf): exact finite deferred-label width via remaining functions and pending strings, then the long-delay exact arithmetic-progression and fixed integer-alphabet result.
- [Long delays](long-delays.pdf): leading memory price from the polytope shape and increment lattice, with uniform branching and (O(r^{p-1})) errors under the stated hypotheses.

The critical threshold equalities, general adaptive memory and independent waiting-time problems are not asserted solved. Supplied computational checks concern the listed finite certificates, not the full asymptotic proofs.

## Verification

Six supplied exact finite scripts freshly passed with source in memory (`online_memory.py`, `linear_memory.py`, `histogram_windows.py`, `deletion.py`, `long_delays.py`, `delayed_records.py`); additional dependent checkers preserved. No fresh Lean or complete proof audit. See [VERIFICATION.md](VERIFICATION.md), [SHA256SUMS](SHA256SUMS), and [SOURCE-BLOBS.tsv](SOURCE-BLOBS.tsv). All copied mathematical and computational files have exact Git blob identity with the pinned private source. Prior public versions are retained.
