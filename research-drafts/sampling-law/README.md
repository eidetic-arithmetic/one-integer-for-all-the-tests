# What score survives a change of sampling law?

**Research draft, December 24, 2026.** This is a short mathematical continuation of the single-query inverse recovery problem. It keeps the same state, signed contraction, input distribution, and public randomness across the test populations; it does not apply to different decoders trained for each population.

- [Main note](sampling-law.md): the exact least balanced score forced by a finite set of mixture-score inequalities is the maximum of the single-test and opposite-sided two-test certificates. A finite test family needs only one or two of its inequalities to certify the optimal bound.
- For independent uniform queries including zero, a constant negative answer already achieves signed score `1−2(1−q⁻ⁿ)/q` without storing the matrix. The usable positive Fourier mean is precisely the measured excess over that benchmark. This is a sharp universal implication, not a memory-optimal construction near the threshold.
- [Fourier proof dependency](fourier-moment.md): the earlier written ordered-moment argument, with no commutativity assumption, converts a positive Fourier mean to an average one-copy recovery lower bound for uniform invertible matrices. The source contains the quantum model and constants. Its original worst-case guarantee and the present average guarantee are distinct.

## Verification and limitations

Run the exact rational checker using only the Python standard library:

```sh
python3 sampling_check.py | diff -u CHECKS.txt -
sha256sum -c SHA256SUMS
```

The checker independently compares the closed formula with the vertices of the full two-dimensional feasible polygon for 1,525 test lists, including all one- and two-test combinations on its rational grid and 300 seeded larger lists. It does not certify the general theorem or the operator moment argument. The manuscript is a written proof with finite regressions, not a new Lean formalization or external referee report.

The sharpness example stores the entire matrix label, using unrestricted dimension. The amount of memory needed immediately above the constant-answer threshold is still open here.

## Source record

See [SOURCE-BLOBS.tsv](SOURCE-BLOBS.tsv). The mathematical statements, proof, and example in the main note are preserved; two proof links target the local excerpt, and an internal attribution link in the ternary example is omitted (the example itself is unchanged). The Fourier proof is a mathematical-only excerpt. The checker is byte-identical to its original. The source revision is `20a36a5f8ab46c467188c760e1e5083ebbe077b6`. No operational data or trial transcripts are included.

## Further sampling research

[What should a success say about its time?](time-of-a-success/README.md) addresses the separate independent population-draw recovery experiment, including noisy time labels, menus and minimax sample counts. It has its own exact manuscript, source provenance, mathematical dependencies and verification checks.
