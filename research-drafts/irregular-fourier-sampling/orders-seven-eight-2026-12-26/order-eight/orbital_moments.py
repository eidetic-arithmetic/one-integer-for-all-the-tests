"""Exact centered orbital moments at endpoint lists by the Schur series."""

from fractions import Fraction as Q
from functools import cache
from math import factorial, prod


def partitions(n, top=None):
    if n == 0:
        yield ()
        return
    top = n if top is None else min(top, n)
    for k in range(top, 0, -1):
        for suffix in partitions(n - k, k):
            yield (k, *suffix)


def determinant(m):
    m = [row[:] for row in m]
    ans = Q(1)
    for i in range(len(m)):
        pivot = next((j for j in range(i, len(m)) if m[j][i]), None)
        if pivot is None:
            return Q(0)
        if pivot != i:
            m[i], m[pivot] = m[pivot], m[i]
            ans = -ans
        ans *= m[i][i]
        for j in range(i + 1, len(m)):
            ratio = m[j][i] / m[i][i]
            for k in range(i + 1, len(m)):
                m[j][k] -= ratio * m[i][k]
    return ans


@cache
def schur(n, k, lam):
    degree = sum(lam)
    centered = [-Q(k, n)] * (n - k) + [1 - Q(k, n)] * k
    h = [Q(1)] + [Q(0)] * degree
    for x in centered:
        for j in range(1, degree + 1):
            h[j] += x * h[j - 1]
    length = len(lam)
    return determinant(
        [
            [h[lam[i] + j - i] if lam[i] + j - i >= 0 else Q(0) for j in range(length)]
            for i in range(length)
        ]
    )


@cache
def moment(n, a, b, d):
    value = Q(0)
    for lam in partitions(d):
        if len(lam) > n:
            continue
        contents = prod(n + j - i for i, r in enumerate(lam) for j in range(r))
        value += schur(n, a, lam) * schur(n, b, lam) / contents
    return factorial(d) * value


def maximum(n, d):
    return max(
        (moment(n, a, b, d), (a, b))
        for a in range(1, n // 2 + 1)
        for b in range(a, n // 2 + 1)
    )
