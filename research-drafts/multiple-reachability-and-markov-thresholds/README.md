# Multiple reachability and Markov thresholds

**Research draft.** This is a work in progress, separate from this repository's released papers. The proof map describes what Lean checks and what remains a written argument.

[Paper](paper.pdf) · [LaTeX source](paper.tex) · [Proof map](PROOF-AUDIT.md) · [Lean library](Lean/Thresholds.lean) · [Exact solver](threshold_solver.py)

Can **one starting point** visit a target nine times? For a fixed positive Markov chain on 20 states, suppose the first state has equilibrium probability 5%. Given a compact convex semialgebraic set of initial distributions, the question is whether one of them puts that probability **strictly above 5% on nine distinct days**. This problem is recursively enumerable complete even arbitrarily close to equilibrium. For the very same chain with a polytope of initial distributions, there is an exact decision algorithm.

| Fixed system | Input | Test | Result |
| --- | --- | --- | --- |
| 9-dimensional integral translation | One polynomial equation | Nine distinct points on a smooth quadric | Undecidable |
| 10-dimensional integral translation | One polynomial equation | Nine distinct points on a hyperplane | Undecidable |
| 20-state doubly stochastic chain | Compact convex semialgebraic uncertainty | Nine strict marginal visits | Undecidable |
| Same chain | Rational vertex polytope | Any prescribed positive count | Decidable |

The first two questions count distinct orbit points. The Markov questions count distinct observation times for one distribution trajectory. A tie at the threshold contributes zero. The test is about the distribution of the chain, independently of individual sample paths.

## How the reductions work

[Karimov, Kelmendi, Ouaknine, and Worrell](https://arxiv.org/abs/2403.06515v2) established nine-visit undecidability with a hyperplane in dimension 10 for semialgebraic sources and dimension 19 for algebraic sources. A symmetric product removes the labels from the times. A quadratic measurement then recovers a degree-nine polynomial from the coefficients of a polynomial of degree eight.

For the Markov construction, after $n$ steps the marginal deviation is exactly $\rho^n q(n)$ for a degree-at-most-18 polynomial $q$ and $\rho=1/37748880$. One missed interval causes a loss larger than all possible gains on the other days. That estimate survives convex mixtures and closure. In [the explicit example](chain20.json) the complete list is **2, 4, 7, 11, 16, 22, 29, 37, and 46**.

The paper also proves the integer-variable count $\min(m,\lfloor k/2\rfloor)$ for $m$ strict visits of a degree-at-most-$k$ polynomial. For a related continuous process with a rational day map, real observation times with gaps of at least one day are decidable and integer days are undecidable.

## Try the solver

Use Python 3.12 and the pinned packages. The solver accepts a rational column-stochastic matrix with real spectrum, a rational observation row, a rational threshold, a list of probability vertices, and a positive visit count. Supply integers or rational strings such as `"1/5"`. Days start at zero.

```sh
python3 -m pip install -r requirements.txt
python3 -B threshold_solver.py < polytope-example.json > solution.json
python3 -B certificate_check.py polytope-example.json solution.json
```

In [the two-vertex example](polytope-example.json) each vertex gives one visit. A single mixture achieves two, on days 1 and 2. The solver reports the exact maximum, last individually possible time, attaining weights, and times. An unbounded result gives a vertex and an infinite progression. An empty vertex list has no witness. [Independent replay](certificate_check.py) checks the spectrum, recurrence, tail, and optimality. Proving optimality by elimination can take exponential time.

## Generate an uncertainty set

```sh
python3 -B convex_source.py --closed --sup < convex-example.json > source.smt2
```

[The example](convex-example.json) encodes $x^2+y=6$ in six states. The solution $(2,2)$ selects days 7 and 14. The output defines a real-arithmetic membership predicate `allowed`. Use `--closed` for compact closure and `--sup` for the coefficient norm in the formal proof. Defaults give an open source and a Euclidean ball. For $r$ unknowns the predicate has $2r+2$ probability arguments. The compiler constructs the set only. It does not search unbounded time schedules.

## Check the paper and code

The [Lean axiom report](Lean/AXIOM-AUDIT.txt) covers 136 public theorems. The formal proofs include the solution equivalences for the [quadric](Lean/Thresholds/Algebraic.lean), [hyperplane](Lean/Thresholds/Hyperplane.lean), and [compact Markov source](Lean/Thresholds/Reduction.lean). Computability and elimination arguments, the continuous-time comparison, and the complete solver analysis have written proofs. The external arithmetic input is [Jones's nine-unknown representation](https://doi.org/10.2307/2273588).

For the full check install [elan](https://github.com/leanprover/elan), Bash, GNU coreutils, TeX with latexmk, and a Z3 shared library discoverable as `z3` or `libz3.so.4`. The toolchain and Mathlib are pinned to 4.36.0. After installing the Python requirements, run the following from the extracted folder.

```sh
(cd Lean && lake exe cache get)
bash verify.sh
```

The script checks the hashes, reproduces the [example data](certificates.json), runs 45 SMT checks and ten regression tests, rebuilds the paper, compares the axiom report, and replays each proof module. To run only the numerical tests use `python3 -B verify.py` and `python3 -B -m unittest -v test_thresholds`.

The minimum dimension for undecidability, general planar multiple reachability, and general polytope verification with complex spectrum remain open here.

## Credit and licensing

Jason Anthony Gray. Assisted by OpenAI Astra and Anthropic Claude.

The [MIT license](LICENSE) covers the code. The manuscript and PDF use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [Citation metadata](CITATION.cff) is included.
