"""Common exact arithmetic for the Fourier determinant certificates."""

from collections import Counter
from functools import cache
from math import comb, factorial, prod

# P(t^2) <= cos(t), with room lost deliberately in the constant term.
DEN = 10**14
COEFF = (
    99649395590098,
    -49613106508296,
    4022988533204,
    -122191430064,
    1651018299,
    -8496930,
)
C = DEN * 4**10 * factorial(10) ** 2


def minorant():
    # On t^2 >= 81 show P(t^2) <= -1 by shifting by 81.
    shifted = [
        sum(COEFF[j] * comb(j, i) * 81 ** (j - i) for j in range(i, 6))
        for i in range(6)
    ]
    assert shifted[0] < -DEN and max(shifted[1:]) < 0
    # Taylor through t^38 is a global minorant. For y=t^2 in [0,81],
    # check Taylor(y) - P(y) by Bernstein coefficients on each unit interval.
    n = 19
    a = [(-1) ** j * DEN * (factorial(38) // factorial(2 * j)) for j in range(n + 1)]
    for j, c in enumerate(COEFF):
        a[j] -= c * factorial(38)
    for k in range(81):
        raw = [
            sum(a[j] * comb(j, i) * k ** (j - i) for j in range(i, n + 1))
            for i in range(n + 1)
        ]
        for r in range(n + 1):
            b = sum(
                raw[i] * comb(r, i) * (factorial(n) // comb(n, i)) for i in range(r + 1)
            )
            assert b > 0
    print("cosine minorant", (n + 1) * 81, "coefficients positive")


def partitions(d, bound=10):
    if d == 0:
        yield ()
    for i in range(min(d, bound), 0, -1):
        for rest in partitions(d - i, i):
            yield (i, *rest)


def z(mu):
    return prod(j**k * factorial(k) for j, k in Counter(mu).items())


@cache
def character(lam, mu):
    """Coefficient of the alternant for lam in the power-sum product for mu."""
    if not mu:
        return int(not lam)
    m = len(lam)
    exps = [a + m - 1 - i for i, a in enumerate(lam)]
    value = 0
    for i in range(m):
        lower = exps.copy()
        lower[i] -= mu[0]
        if lower[i] < 0 or lower.count(lower[i]) > 1:
            continue
        sign = (-1) ** sum(a > lower[i] for a in lower[i + 1 :])
        desc = sorted(lower, reverse=True)
        smaller = tuple(a + i + 1 - m for i, a in enumerate(desc) if a + i + 1 > m)
        value += sign * character(smaller, mu[1:])
    return value


def content(lam):
    return Counter(j - i for i, k in enumerate(lam) for j in range(k))


def terms(d, n=10):
    """Yield sparse summands of the integer numerator before powers of n.

    Multiply additionally by n^(len(rho)+len(sigma)) and divide by
    C times the product over boxes of (n+content).
    """
    parts = [r for r in partitions(d) if 1 not in r]
    scale = COEFF[d // 2] * 9**d * 4 ** (10 - d) * factorial(d)
    for lam in partitions(d):
        if len(lam) > n:
            continue
        row = [character(lam, r) * (factorial(10) // z(r)) for r in parts]
        yield (
            content(lam),
            [
                (p, q, scale * u * v)
                for p, u in zip(parts, row, strict=True)
                if u
                for q, v in zip(parts, row, strict=True)
                if v
            ],
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("The certificate requires Python assertions.")
    minorant()
    for d in range(11):
        for mu in partitions(d):
            for nu in partitions(d):
                a = sum(character(p, mu) * character(p, nu) for p in partitions(d))
                assert a == (z(mu) if mu == nu else 0)
    print("character column orthogonality through degree ten")
