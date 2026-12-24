"""Independent exact checks of the determinant identities in the certificates."""

from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb, factorial, prod

import four_nodes
import many_nodes
import ten_slots
from cosine_moments import COEFF, DEN, C, terms


def vandermonde(x):
    return prod(b - a for a, b in combinations(x, 2))


def direct(a, b, last):
    """Leibniz expansion in the original matrix, before dividing.

    Use mean-zero integer grids throughout.
    """
    n = len(a)
    k = n * (n - 1) // 2
    assert sum(a) == sum(b) == 0
    scale = F(prod(factorial(i) for i in range(n)), vandermonde(a) * vandermonde(b))
    values = [0 for _ in range(last + 1)]
    for c in permutations(b):
        sign = (-1) ** sum(u > v for u, v in combinations(c, 2))
        t = sum(u * v for u, v in zip(a, c, strict=True))
        for j in range(last + 1):
            values[j] += sign * t ** (k + j)
    return [v * scale / factorial(k + j) for j, v in enumerate(values)]


def spaced(a, b):
    """Consecutive nodes in a give a product of sinh(t)/t factors."""
    step = a[1] - a[0]
    assert all(x == a[0] + i * step for i, x in enumerate(a))
    p = [F(1)] + [F(0)] * 10
    for x, y in combinations(b, 2):
        z = F(step * (y - x), 2)
        for j in range(10, 1, -1):
            p[j] += sum(p[j - k] * z**k / factorial(k + 1) for k in range(2, j + 1, 2))
    return p


def moment(n, d, a, b):
    def power(x, p):
        return prod(sum(t**j for t in x) for j in p)

    return sum(
        F(
            sum(w * power(a, p) * power(b, q) for p, q, w in rows),
            C * prod(n + i for i in factors.elements()),
        )
        for factors, rows in terms(d, n)
    )


def diagrams(a, b, direct_coefficients):
    """Evaluate the three-variable Schur formula from the order-four proof."""

    def shapes(a):
        w = a[-1] - a[0]
        h = [(x - a[0]) * F(1, w) for x in a[1:-1]]

        def val(f):
            return sum(
                int(c) * h[0] ** int(i) * h[1] ** int(j)
                for (i, j), c in f.to_dict().items()
            )

        return [F(w ** (2 * j), 4**j) * val(f) for j, _, f in four_nodes.schur()]

    ans = [0] * (four_nodes.K + 1)
    for x, y, (j, t, _) in zip(shapes(a), shapes(b), four_nodes.schur(), strict=True):
        ans[j] += F(48, t) * x * y
    assert direct_coefficients[::2] == ans


def lists(n):
    def centered(x):
        return [n * t - sum(x) for t in x]

    a = centered([j**3 + j if n <= 7 else j for j in range(n)])
    b = centered([j * j + 3 * j for j in range(n)])
    return a, b


def lift_check(n, x):
    """Sample without replacement, then insert the missing coincidences."""
    k = min(n, 10)
    # A distinct-index average on k slots at a vertex with i plus signs.
    for d in range(0, 11, 2):
        for p in ten_slots.partitions(d):
            if 1 in p:
                continue
            weights = ten_slots.lift(n, p)
            m = n // 3
            avg = 0
            for v, w in weights.items():
                if len(v) > k:
                    continue
                r = sum(i % 2 for i in v)
                value = sum(
                    F((-1) ** (r - j) * comb(m, j) * comb(n - m, r - j), comb(n, r))
                    for j in range(r + 1)
                )
                avg += w * value
            assert avg / n**d == prod(sum(t**j for t in x) / n for j in p)


def endpoint_kernel(n):
    """Two ten-slot samples, each with five entries of each sign."""
    total = F(0)
    for d in range(0, 11, 2):
        raw = list(ten_slots.partitions(d))
        sides = ten_slots.numerators(d, n, raw)
        row = []
        for v in raw:
            r = sum(i % 2 for i in v)
            h = sum((-1) ** (r - j) * comb(5, j) * comb(5, r - j) for j in range(r + 1))
            count = ten_slots.perm(10, len(v)) * prod(comb(10, i) for i in v)
            assert h * count % comb(10, r) == 0
            row.append(h * count // comb(10, r))
        values = [(ten_slots.fmpz_mat([row]) * mat).entries() for mat, _ in sides]
        total += F(
            sum(int(u) * int(v) for u, v in zip(*values, strict=True)),
            sides[0][1] * sides[1][1] * ten_slots.SCALE**2,
        )
    return total


def check():
    for n in range(10, 18):
        v = endpoint_kernel(n)
        assert v > 0 if n < 17 else v < 0
        print(n, "balanced sample, millionths rounded down", v * 10**6 // 1)
    den, fields = many_nodes.coefficients()
    for n in [3, 4, 5, 6, 7, 8, 10, 11, 13, 15, 16, 17, 31]:
        a, b = lists(n)
        co = direct(a, b, 30 if n == 4 else 10) if n <= 7 else spaced(a, b)
        if n == 4:
            diagrams(a, b, co)
        full = 0
        for d in range(0, 11, 2):
            predicted = co[d] * factorial(d) * F(9, 4) ** d * F(COEFF[d // 2], DEN)
            assert predicted == moment(n, d, a, b)
            full += predicted
        if 5 <= n <= 15:
            m = n // 3
            avg = F(2 * m, n) - 1
            lift_check(n, [1 - avg] * m + [-1 - avg] * (n - m))
        if n >= 16:

            def power(x, p, length):
                return prod(
                    F(sum(t**r for t in x), len(x))
                    for r in p + (2,) * (length - len(p))
                )

            shift = n - many_nodes.START
            combined = sum(
                int(poly(shift)) * power(a, p, u) * power(b, q, v)
                for (p, q, u, v), poly in fields.items()
            )
            assert combined / int(den(shift)) == full
        print(n, "OK")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("The certificate requires Python assertions.")
    check()
