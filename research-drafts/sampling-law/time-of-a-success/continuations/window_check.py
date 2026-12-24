"""When does one more observation change a binary decision?

Run with NumPy and SciPy. With fixed prefix counts compare an exact integer
sum over all remaining counts and a sum charging only pivotal observations.
The printed large examples use the latter, evaluated in logarithms.
"""

from math import comb, log, log1p

import numpy as np
from scipy.special import gammaln, logsumexp


def direct(k, d, n):
    """Overlap for p=(k+1)/(2k), q=(k-1)/(2k), conditional weights 1,(q/p)^d.

    Numerator with denominator (k+1)^d (2k)^n.
    """
    high, low = k + 1, k - 1
    return sum(
        comb(n, x) * min(
            high ** (x + d) * low ** (n - x),
            low ** (x + d) * high ** (n - x),
        )
        for x in range(n + 1)
    )


def check():
    count = 0
    for k in (2, 3, 8, 64):
        for d in range(10):
            for n in range(24):
                x = (n - d) // 2
                gain = (2 * k) * direct(k, d, n) - direct(k, d, n + 1)
                expected = 0
                if 2 * x == n - d and x >= 0:
                    expected = (
                        2 * comb(n, x) * (k + 1) ** (x + d) * (k - 1) ** (n - x)
                    )
                assert gain == expected
                count += 1
    print("direct integer checks", count)


def charge(k, d, start, end):
    """Log of the overlap lost between two observation counts."""
    first = max(d, start + (d - start) % 2)
    pieces = []
    for low in range(first, end, 131072):
        n = np.arange(low, min(low + 131072, end), 2, dtype=float)
        x = (n - d) / 2
        terms = (
            gammaln(n + 1) - gammaln(x + 1) - gammaln(n - x + 1)
            + x * log((k + 1) / (2 * k))
            + (n - x) * log((k - 1) / (2 * k))
        )
        pieces.append(logsumexp(terms))
    return logsumexp(pieces) - log(k)


def price(m, s):
    if s >= m:
        return (s + m) ** 2 / s
    if 2 * m <= 1 + s:
        return 4 * m
    return (1 + s) ** 2 / (1 + s - m)


def inverse(beta, s):
    r = 1 + s
    if s and beta >= r / s:
        return 1.0
    if beta <= 3 * s - 1:
        return (s * (r + beta)) ** 0.5 - s
    if beta <= r:
        return (beta + r) / 4
    return beta * r / (beta + r)


def algebra():
    count = 0
    for s in np.arange(129) / 32:
        last = 0.0
        for m in np.arange(1, 128) / 128:
            t = min(max(m, s), s + 1 - m)
            y = price(m, s)
            assert abs(y - (m + t) ** 2 / t) < 1e-11 and y > last
            assert abs(inverse(y - 1 - s, s) - m) < 1e-11
            last = y
            count += 1
    print("price and inverse checks", count)


def experiment():
    k = 64
    rate = -log1p(-1 / k**2) / 2
    sizes = (2**15, 2**18, 2**21)
    print("N times rate", *(round(n * rate, 4) for n in sizes))
    print("prefix share, suffix length, observed costs, limiting quadratic cost")
    for m, s in ((0.25, 0), (0.75, 0), (0.75, 0.25), (0.5, 0.25),
                 (0.75, 0.75), (0.5, 1), (0.5, 2)):
        row = []
        for n in sizes:
            h = round(m * n)
            assert h % (2 * k) == 0
            start = round(s * n)
            value = charge(k, h // k, start, start + n - h)
            row.append(round(-value / (n * rate), 5))
        print(m, s, *row, round(price(m, s), 5), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    check()
    algebra()
    experiment()
