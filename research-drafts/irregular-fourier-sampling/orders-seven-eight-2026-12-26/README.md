# Fourier thresholds seven and eight, and structural continuations

**Research draft, Jason Gray and collaborators (assisted by OpenAI Astra, Sol and Luna where attributed in the original manuscripts).** Public archival release: **26 December 2026 UTC**. Exact source snapshot: [14d4cf83792073c86fa94f1c0b28b3d5bb182447](https://github.com/Jason1649/Math/tree/14d4cf83792073c86fa94f1c0b28b3d5bb182447). The original manuscript/source attribution and dates are preserved. The source checkpoints for the new mathematical work are:
- the-seventh-singular-sample.tex: 2026-12-26T00:57:38Z — [bbb509f915](https://github.com/Jason1649/Math/commit/bbb509f915edde6b72ac48376650198feacb2118)
- the-eighth-singular-sample.tex: 2026-12-26T01:26:03Z — [46e4915cf9](https://github.com/Jason1649/Math/commit/46e4915cf91b7a1a785f11eaea949e38decccabc)
- one-fourier-outlier.tex: 2026-12-26T01:49:30Z — [2d9d35cb51](https://github.com/Jason1649/Math/commit/2d9d35cb51a3b24aa6f68284112c4f1f0adafc3e)
- balanced-fourier-spectrum.tex: 2026-12-26T02:38:10Z — [1304a8ad14](https://github.com/Jason1649/Math/commit/1304a8ad147d8f476c8ca7f6c7f2d2d2d9e96a4a)
- endpoint-fourier-tests.tex: 2026-12-26T02:05:55Z — [dde26906e1](https://github.com/Jason1649/Math/commit/dde26906e1c02dff9d822cf5390e798b1abf97a3)
- exceptional-fourier-knots.tex: 2026-12-26T02:35:14Z — [c9a99ad8df](https://github.com/Jason1649/Math/commit/c9a99ad8df0a052b832c3f8ad323f65717a15917)
- linear-aperture-conditioning.tex: 2026-12-26T00:42:36Z — [7fdc73872e](https://github.com/Jason1649/Math/commit/7fdc73872ed24c72ae30099d6ec2487063afde8b)

## Results and boundaries

- [Order seven](the-seventh-singular-sample.pdf): sharp unrestricted infimum (14.628840391932841424\ldots), not attained on distinct lists. The unique normalized equality orbit is (6+1) opposite (3+1+3); the exact power-sum budget jumps from twelve to fourteen. The global proof uses a 40-cell finite certificate.
- [Order eight](the-eighth-singular-sample.pdf): sharp unrestricted infimum (2j_{7/2,1}=13.975864001001039918\ldots), not attained on distinct lists. The normalized equality orbit is (7+1) opposite (4+4); the moment budget jumps from fourteen to sixteen. Its supplied certificate covers 278,218,276 labels.
- [One outlier against arbitrary knots](one-fourier-outlier.pdf): sharp shortest interval with one vanishing simplex average, in **every order**, with balanced endpoint multiplicities (plus a midpoint in odd order), and a uniform conditioning law. This is **not** the universal two-spectrum extremizer principle.
- [Balanced Fourier critical length](balanced-fourier-spectrum.pdf): updated written proof of the balanced endpoint theorem, including odd midpoint critical length and uniqueness against arbitrary times. The original even-order conjecture result was published in the previous collection; this continuation also develops higher real-zero counts and the unbalanced split exclusion.
- [Endpoint and reflection tests](endpoint-fourier-tests.pdf): sharp aperture (P_9) and (P_{10}) when either list is symmetric or has only two locations; the opposite list is arbitrary. Unrestricted orders nine and ten remain open.
- [Exceptional knots](exceptional-fourier-knots.pdf): sharp threshold in the stated two-exception symmetric model, and at sufficiently large orders when deleting at most (n^\delta) knots leaves a cluster of RMS spread at most (c_*/\sqrt n), for absolute constants. The proof uses an Airy-derivative determinant and no universal all-order conclusion is asserted.
- [Linear-aperture conditioning](linear-aperture-conditioning.pdf) gives the updated relative singular-value and recovery bounds at small fixed linear apertures. The updated [fifth/sixth manuscript](the-fifth-singular-sample.pdf) is a directly cited earlier dependency, not a new claim about orders five or six.

The draft claims above are from the supplied written manuscripts. The new packages supersede the historical “unrestricted order seven/eight open” statements in the older reading editions. The complete unrestricted first-zero classification in orders nine onward remains open.

## Verification

Fresh `seven_bounds.py`, `order-eight/eight_bounds.py`, `endpoint-tests/endpoint_bounds.py` and `one-outlier/odd_bounds.py` passed (in-memory source loading, exact rational arithmetic); the source assertions read the pinned CPP/include resources unchanged. `odd_splits.py` and `ninth_split.py` also passed exact symbolic checks; `conditioning_check.py`, `aperture_check.py`, and `endpoint-tests/interlacing_check.py` ran numerical diagnostics. **The full C++ GMP/OpenMP certificate enumerations and native python-flint Arb/Gram checks were not freshly rerun**: current workspace is read-only and python-flint unavailable. Full replay scripts are supplied verbatim. No new Lean, independent complete proof audit or new typeset build is claimed. See [VERIFICATION.md](VERIFICATION.md), [SHA256SUMS](SHA256SUMS), and [SOURCE-BLOBS.tsv](SOURCE-BLOBS.tsv). All copied mathematical and computational files have exact Git blob identity with the pinned private source. Prior public versions are retained.
