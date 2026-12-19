# One power witness in Presburger arithmetic

**Research draft.** This is a work in progress, separate from this repository's released papers. The proof map describes what Lean checks and what remains a written argument.

[Paper](paper.pdf) · [LaTeX](paper.tex) · [Proof map](PROOF-AUDIT.md) · [Lean](Lean/) · [Exact example](example.py)

Can one power of an integer certify that a program halts? Yes, when the verifier can challenge the certificate using powers of two multiplicatively independent bases. For instance, take powers of 2 and 3. Once the variables range over the indicated sets, the verifier needs only addition, order, zero, and one.

Let $P_c=\{c^n:n\ge0\}$. Fix integers $a,b>1$ such that $a^i=b^j$ for nonnegative $i,j$ only when $i=j=0$. The following truth problems are recursively enumerable complete under computable many-one reductions.

| Theorem | One existential value | Universal values |
| --- | --- | --- |
| A | A member of $P_b$ | Seven from $P_b$ and three from $P_a$ |
| B | A member of $P_b$ | The same ten, each at most the witness |
| C, for $a>b$ | A member of $\{a^n+b^n:n\ge0\}$ | 21 from that same set, each at most the witness |

Negating the sentences gives co-recursively enumerable complete truth problems for the dual prefixes. We leave the smallest possible universal blocks open.

## How the first witness disappears

[Sean Reid](https://arxiv.org/abs/2612.19489v3) encoded a computation by its initial and final powers. Following his Remark 7.2, a digit at the final address determines the initial scale. A separate nonzero test makes this observation work inside a universal formula. Without that test, an address with zero remainder could pass every challenge. Negating Theorem A answers the single-outer-power question in Section 8 of Reid's paper. Theorems B and C bound the challenges and read both bases from two consecutive values of one recurrence.

## Reproduce the checks

Use Python 3, Bash, a TeX installation with latexmk and the packages in [paper.tex](paper.tex), and [elan](https://github.com/leanprover/elan). The first command runs independently of Lean and TeX.

```sh
python3 -B example.py
(cd Lean && lake exe cache get)
bash verify.sh
```

The example reproduces the first terminal exponent 339 for Reid's increment-and-halt program at bases 3 and 2. The initial exponent is 336. The bounded witness exponent is 344, and the recurrence witness index is 345. The script also tests a zero remainder, skipped indices, and the upper bound on extracted powers.

The [Lean 4.36 library](Lean/) imports Reid's [PresburgerPowers](https://github.com/sean-reid/PresburgerPowers) with Mathlib v4.36.0. The prefix transformations are proved against his exact matrix. The halting equivalences assume his `MatveevBound`. Hardness additionally assumes `MinskyHard`. The enumeration arguments and expansion of the formula templates into ordinary syntax are written proofs. See the [axiom audit](Lean/AXIOM-AUDIT.txt) and [claim-by-claim map](PROOF-AUDIT.md).

## Credit and licensing

Nick Etz and Jason Gray. Assisted by OpenAI Astra and Anthropic Claude.

The [MIT license](LICENSE) covers the code. The manuscript and PDF use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Reid's library remains under its own [MIT license](https://github.com/sean-reid/PresburgerPowers/blob/main/LICENSE).
