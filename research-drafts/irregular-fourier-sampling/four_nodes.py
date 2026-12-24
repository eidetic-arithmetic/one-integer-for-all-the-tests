"""Exact Bernstein test for the normalized order-four determinant.

Requires python-flint. No evaluation of a trigonometric function.
"""

from math import comb, factorial, lcm

from flint import fmpz_mat, fmpz_mpoly_ctx

K = 15
D = 2 * K


def schur():
    """Yield j, factorial product, 4^j times the Schur polynomial."""
    s, t = fmpz_mpoly_ctx.get(("s", "t")).gens()
    a, b, c = (1 + s - t) ** 2, (1 - s + t) ** 2, (1 - s - t) ** 2
    e1, e2, e3 = a + b + c, a * b + b * c + c * a, a * b * c
    h = {-2: 0, -1: 0, 0: s**0}
    for j in range(1, K + 1):
        h[j] = e1 * h[j - 1] - e2 * h[j - 2] + e3 * h[j - 3]
    for j in range(K + 1):
        for r in range(j // 3 + 1):
            for q in range(r, (j - r) // 2 + 1):
                p = j - q - r
                den = factorial(2 * p + 4) * factorial(2 * q + 2) * factorial(2 * r)
                u, v = p - r, q - r
                poly = h[u] * h[v]
                if v:
                    poly -= h[u + 1] * h[v - 1]
                yield j, den, e3**r * poly


def check():
    shapes = [(i, j) for i in range(D + 1) for j in range(i, D - i + 1)]
    scale = lcm(*(comb(D, j) for j in range(D + 1)))
    convert = fmpz_mat(
        [
            [comb(i, j) * (scale // comb(D, j)) for j in range(D + 1)]
            for i in range(D + 1)
        ]
    )
    columns = [[] for _ in range(K + 1)]
    prices = [[] for _ in columns]
    for j, den, polynomial in schur():
        coeff = fmpz_mat(D + 1, D + 1)
        for (r, s), value in polynomial.to_dict().items():
            assert r + s <= 2 * j
            coeff[r, s] = value
        result = convert * coeff * convert.transpose()
        columns[j].append([result[i, k] for i, k in shapes])
        prices[j].append(den)
    # For t = Q^2/81 use degree K in the Bernstein basis on [0,1].
    # The following common denominator includes both list conversions.
    common = lcm(
        *((16**j) * den * comb(K, j) for j, group in enumerate(prices) for den in group)
    )
    matrices = []
    for j, group in enumerate(columns):
        factors = [
            48 * (-81) ** j * (common // ((16**j) * den * comb(K, j)))
            for den in prices[j]
        ]
        left = fmpz_mat(group)
        right = fmpz_mat(
            [
                [entry * c for entry in row]
                for c, row in zip(factors, group, strict=True)
            ]
        )
        matrices.append(left.transpose() * right)

    n = len(shapes)
    bad = shapes.index((0, 0)) * n + shapes.index((0, D))
    reverse = (bad % n) * n + bad // n
    total = common * scale**4
    assert matrices[0] == fmpz_mat(n, n, [total] * n**2)
    weakest = total
    for i in range(K + 1):
        data = sum((matrices[j] * comb(i, j) for j in range(i + 1)), fmpz_mat(n, n))
        entries = data.entries()
        entries[bad] = entries[reverse] = total
        weakest = min(weakest, min(entries))
    assert weakest * 1000 >= 6 * total
    assert 4 * 9**32 * 1000 < 2 * factorial(31)
    print("shapes", n, "checked", (n * n - 2) * (K + 1))
    print("minimum in millionths, rounded down", weakest * 10**6 // total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("The certificate requires Python assertions.")
    check()
