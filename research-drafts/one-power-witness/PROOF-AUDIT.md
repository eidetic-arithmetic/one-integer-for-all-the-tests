# Proof map

[L] means the indicated assertion has a Lean proof. [C] means a cited result. [W] means a written argument. A statement may combine several kinds of evidence. The declarations below are in the `OnePower` namespace.

| Paper | Coverage | Location |
| --- | --- | --- |
| Section 2, input reduction | [C] Reid's equation (2), Theorem A, and Corollary 3.1 supply the machine sentence. [L] Its Lean definitions and conditional halting equivalence are imported directly. | [Paper](https://arxiv.org/abs/2612.19489v3) and [PresburgerPowers](https://github.com/sean-reid/PresburgerPowers) |
| Lemma 1 | [L] `read_a` from Reid, `leading_unique`, `leading_exists`, `terminal_digit`, and `recover` give existence, uniqueness, and recovery. | [Recovery](Lean/OnePower/Recovery.lean) |
| Theorem A | [L] `one_iff_phi` is the prefix equivalence for every machine. `one_compiled`, `theorem_A`, and `one_hard` give the compiled equivalence, halting reduction, and many-one hardness. [C, W] Enumeration uses [KLNOW, Theorem 1](https://doi.org/10.1137/1.9781611978322.89). | [Recovery](Lean/OnePower/Recovery.lean), [Reduction](Lean/OnePower/Reduction.lean) |
| Lemma 2 | [L] `seven_bounded` and `ten_bounded` give both equivalences at fixed witnesses including failed tests. | [Bounds](Lean/OnePower/Bounds.lean) |
| Theorem B | [L] `padding_exists`, `bounded_iff_phi`, `bounded_compiled`, `theorem_B`, and `bounded_hard`. [W] Finite search at each witness. | [Bounds](Lean/OnePower/Bounds.lean), [Reduction](Lean/OnePower/Reduction.lean) |
| Lemma 3 | [L] `increasing`, `successive`, `read_term`, and `pair_iff` identify and decode adjacent terms. | [Sums](Lean/OnePower/Sums.lean) |
| Theorem C | [L] `same_queries`, `ten_iff`, `sums_iff_bounded`, `sums_compiled`, `theorem_C`, and `sums_hard`. [W] Finite search at each witness. | [Sums](Lean/OnePower/Sums.lean), [Reduction](Lean/OnePower/Reduction.lean) |
| All duals and syntax | [L] `compiler_primrec` constructs the pair of a multiplier exponent and a postfix matrix. [W] Expanding the fixed guard templates, moving universal quantifiers to the front, clearing constant denominators, and negating the resulting formulas. | [Reduction](Lean/OnePower/Reduction.lean), [paper](paper.pdf) |
| Examples | [L] `zero_remainder` rejects an empty leading-power test. `example_readout` checks the exact digits, padding, and sum pair. The [Python script](example.py) separately searches terminal exponents 0 through 400 for one program. | [Examples](Lean/OnePower/Examples.lean) |

## Reading the hypotheses

The three prefix equivalences and their compiled versions do not need multiplicative independence, a transcendence bound, or machine universality. The compiler encodes an exponent and a formula in the nine old input slots. Each of `TrueOne`, `TrueBounded`, and `TrueSums` interprets that code through the indicated fixed template. Rational division is by positive constants, and `cast_val` proves that the floor used to pass an integral valuation to the postfix evaluator is exact.

The declarations `theorem_A`, `theorem_B`, and `theorem_C` compose these equivalences with Reid's `phi_iff_halts`. They take multiplicative independence and `MatveevBound a b`, the lower bound on nonzero linear forms in logarithms specified in his `Statement.lean`. The three hardness declarations further take `MinskyHard`, the reduction of every recursively enumerable predicate to halting of two-counter machines from empty counters, specified in his `Sentences.lean`. These are explicit arguments. An axiom audit does not discharge those arguments.

The paper uses Reid's published preprint for the reduction. The Lean theorems verify the translations and conditional hardness. They do not implement a general parser or decide arbitrary quantified formulas. [Audit.lean](Lean/Audit.lean) prints the dependencies of all 31 public theorems. [AXIOM-AUDIT.txt](Lean/AXIOM-AUDIT.txt) contains only `propext`, `Classical.choice`, and `Quot.sound`. The verification script replays each module separately.
