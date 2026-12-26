"""Centered absolute moments for a projected Haar column."""

from functools import cache
from fractions import Fraction as Q
from math import comb, factorial


@cache
def moment(k, n, m):
    if not m:
        return Q(1)
    center = Q(k, n)
    out = Q(0)
    base = factorial(n - 1) // (factorial(k - 1) * factorial(n - k - 1))
    for side, end in [(-1, center), (1, 1 - center)]:
        for i in range(k):
            for j in range(n - k):
                coefficient = (
                    comb(k - 1, i)
                    * comb(n - k - 1, j)
                    * center ** (k - 1 - i)
                    * (1 - center) ** (n - k - 1 - j)
                )
                if side ** (i + j) * (-1) ** j < 0:
                    coefficient = -coefficient
                out += coefficient * end ** (m + i + j + 1) / (m + i + j + 1)
    return base * out


@cache
def max_moment(n, m):
    return max(moment(k, n, m) for k in range(1, n // 2 + 1))
