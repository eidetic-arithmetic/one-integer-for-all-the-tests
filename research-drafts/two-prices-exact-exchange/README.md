# The two prices of exact exchange can conflict

**Research draft, 24 December 2026.** Jason Gray.

[Manuscript (PDF)](two-prices.pdf) · [LaTeX source](two-prices.tex) · [Supporting proof excerpts](DEPENDENCIES.md) · [Finite checker](two_prices_check.py) · [Verification](VERIFICATION.md) · [Checksums](SHA256SUMS)

Exact exchange asks for record supports that reproduce exactly the change in feasible promises when a new operation is introduced, including preservation of every minimal conflict that remains. The manuscript studies two exponential prices: number of records and reciprocal of the least shared record probability within a persistent conflict.

- For the eight-case example (four ordinary colors, one distinguished case, three services), separate optimal growth factors are 7 for the alphabet and 4 for reciprocal common mass; at alphabet growth 7 the optimal second factor is exactly 4(3/2)^(3/7), approximately 4.75913. This is a genuine exponential tradeoff, even allowing joint readings and arbitrary real probability laws.
- Theorem 2.1 characterizes the full achievable rate region for finitely specified one-coordinate legal boxes, arbitrary factorwise shrinking, and maximum incidence charged to each slot word. For every input law one must find **one** containing-box channel satisfying the total mutual-information bound and all conditional mutual-information bounds simultaneously.
- Formula (R) gives a finite weighted optimization over reference probability rows. The result needs the factor-projection legality used in Section 2; it is not a general assertion for arbitrary long legal boxes.
- The other endpoint (least alphabet rate at reciprocal common mass rate log 4) remains between log 7.23 and log 9. The pair-versus-triple contrast is in the stipulated exact-exchange model.

The original manuscript and checker are copied unchanged from the private Math revision `bfcea39786`. Its citations to precise prior mathematical results are reproduced as [proof excerpts](DEPENDENCIES.md) to make the mathematical inputs readable without repository access. No unrelated historical material or session records are included. This is a written research draft; the finite checker is not a general proof certificate and there is no full Lean or independent mathematical review claimed.
