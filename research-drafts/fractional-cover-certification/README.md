# Fractional cover certificates — mathematical research drafts

These companion manuscripts study how much of a finite obstruction must be kept to retain a specified fraction of its cover number. The new lower-bound construction turns a sharp analytic inequality into many distinct nearly optimal covers. The upper bound works without a bound on the ambient vertex set.

## 1. More than half a fiber

[Original PDF](half-a-fiber.pdf) · [LaTeX](half-a-fiber.tex) · [finite checks](fiber_check.py)

Let a bounded nonnegative function on the unit circle satisfy `g(x)+g(y)+g(x+y) ≤ 1` almost everywhere. For every nonzero integer frequency a, the draft proves the sharp inequality

```
∫ g(x)(1 − (π²/12)cos(2πax)) dx ≤ 1/3.
```

The multiplier π²/12 is optimal, even with g≤1/2. For means α∈[1/4,1/3], the maximal negative real first coefficient at the chosen frequency is (4−12α)/π². The proof uses a three-variable constant-sum coupling of monotone marginals (Wang and Wang, Theorem 2.4) and an absolutely continuous cyclic perturbation preserving the sum, so an almost-everywhere inequality can be used under the coupling.

A measurable subset A of a torus with density at least 0.259 must have additive triple integral greater than 10⁻¹⁴ or some primitive character whose excess density over one half integrates to more than 10⁻⁵ across its fibers. If both obstructions vanish, the inequality α+(π²/12)α²/(1−α)≤1/3 gives a threshold between 0.25892 and 0.25893. The torus threshold is an upper bound, not an asserted sharp threshold for sets. The finite grid optimizers suggested the continuous proof; no limiting extrapolation of the numerical solutions is used as proof.

**Hypergraphs:** for all sufficiently large transversal numbers t and integer degree caps b up to exp(c log t / log log t) for an absolute c>0, the draft constructs rank-at-most-three hypergraphs with τ(H)=t and maximum degree ≤b such that every induced subhypergraph retaining at least 0.9t of the transversal number needs at least c′tb vertices. The matching upper bound O(tb) is elementary for all b, so this order is sharp within that range. The unrestricted lower bound grows past t times any fixed power of log t, but does not establish a fixed power t^(1+δ). The unrestricted sharp order is still open.

**Ordinary graph edge preservation:** for arbitrarily large graph orders n, every spanning subgraph preserving the vertex-cover number within additive 10⁻¹⁷n can require n exp(c₁ log n / log log n) edges. This is about edge count for the full graph’s cover value, not the number of induced vertices or a simultaneous guarantee on every induced bipartite subgraph.

## 2. How many failures prove ninety per cent of the loss?

[Mathematics-only PDF](keeping-a-fraction.pdf) · [LaTeX](keeping-a-fraction.tex) · [extractor](fraction.py) · [finite checks](fraction_check.py) · [exact-certificate predecessor excerpt PDF](exact-certificate-excerpt.pdf) ([LaTeX](exact-certificate-excerpt.tex))

A table of choice options at each of q reports defines a rank-r hypergraph by selecting one failed task from each option. Its value is the minimum transversal number, and restricting to a set of tasks gives the induced subhypergraph. For fixed r=k+1≥3, ε∈(0,1), a threshold t and at most b reports per task, the manuscript proves a retained set of order

```
t min{ b, t^(k−1)/L_j(t), q^((k−1)/k)/L_j(q)^(1/k) },
```

where L_j denotes j iterations of max(1, log₂), with constants and finite j depending on r and ε. This preserves at least (1−ε)t of the value. In particular rank three admits a universal o(t²) upper bound at fixed slack. The underlying ordered matching theorem bounds the number of rounds in terms of the size n of each payment set covering previous matchings, even with unbounded ambient vertex set and at most n missed prior members per round.

The two-Boolean-cube construction gives a lower bound Ω(t log²t) for 90% retention, strengthened by the analytic sequel above. For rank two the induced-vertex retention guarantee is linear. The exact (zero-slack) predecessor gives order t min{b, q^((r−2)/(r−1)), t^(r−2)} under its hypotheses and is included as the mathematical theorem/proof excerpt only.

## Reproduction and provenance

Run with Python 3. The default tests use the standard library; the optional grid optimizations use NumPy and SciPy:

```sh
sha256sum -c SHA256SUMS
python3 -B fiber_check.py
python3 -B fraction_check.py
python3 -B fiber_check.py --lp
```

Fresh replay of the mathematical tests completed with zero exit: exact rational margins, finite sign-code and parity checks, 216 triangle-gadget states, 16,522 labelled hypergraphs on one through four vertices and 65,563 extraction outcomes, 800 generated tables and 4,212 outcomes, 29 batched examples with 268 rounds, and all 65,536 projection families for the d=4 cube (944 admissible, five maximal; 512 attached vertices and transversal number 216). All fifteen optional linear programs (five finite cyclic grids and three means) reproduced the stated numerical behavior using NumPy 2.3.5 and SciPy 1.17.0. These numerical diagnostics are not certificates of the continuous or asymptotic theorems. See [recorded output](VERIFICATION.txt).

The monotone-density coupling input was checked against Wang and Wang's paper, including the boundary mean 1/3 case at n=3. The numerical threshold margins were separately checked. This is evidence supporting the stated proof, not a complete independent specialist proof audit, a priority claim, or a Lean formalization.

The original half-fiber manuscript/PDF and pure mathematical helper code are byte-identical to their pinned source blobs. The companion is a mathematics-only edition: one unrelated application paragraph is omitted, the checker omits the corresponding application replay, and its exact-certificate dependency is an excerpt retaining the relevant theorem and proof. No other mathematical sections or synthetic checks were changed. The companion and the predecessor excerpt PDFs were rebuilt twice with pdfTeX 1.40.26; the final logs have no undefined references. They are labeled derivatives, not copies of the original private PDFs. [Source table](SOURCE-BLOBS.tsv) documents the exact original and edited identities.

## Continuation: exact certificates from overlapping observations

[Mathematical proof note](overlapping-observations.md) · [binary overlap checker](overlap_check.py) · [three-report checker](three_reports.py)

Two exact finite results concern adversarial ambiguity (each task is charged only once, even if multiple possible replies can fail).

- For any simple graph without isolated vertices, with m>0 edges and minimum edge-cover size ρ, a two-step policy chooses a vertex, receives a bit (either or both bits may be possible), then chooses an incident edge. Every task has a fixed set of bad final edges **independent of the reported bit**. The largest minimal certificate for threshold t is exactly (2m−ρ)t for every positive integer t. This extends deterministic binary overlap to adversarial ambiguity, not arbitrary report-dependent bad-edge sets.
- In the one-report model with three possible reports, each allowing up to r options with arbitrary failure sets, the largest minimal certificate for threshold t is exactly rt+max(0,r−3)⌊t/2⌋. The triangle extremizer reaches it. Reusing a first report count before a policy is chosen does not establish the same bound for general observation histories.

The note also contains two finite exploratory checks ([tree replacement cuts](tree_check.py), [tuple construction](tuples_check.py)). They test synthetic overlapping-history examples; no unrestricted higher-depth theorem is asserted. Independently reran all four exact code files with Python 3 and assertions enabled; see [the check receipt](VERIFICATION.txt). The note is an edited mathematics-only excerpt, including the predecessor's deterministic sharpness construction so it is self-contained; the checker sources are exact. No full proof or Lean audit.
