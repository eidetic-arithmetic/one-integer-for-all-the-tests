"""A tridiagonal calculation on a short prefix for the binomial grid.

Uses only integer and rational operations. The vector is constant beyond
the last retained vertex. No table indexed by all trials or all levels.
"""

from fractions import Fraction as Q
from math import ceil

from local_rule import depth, edge, log_ratio


def positive(k, edges):
    """Positive definiteness for kI minus the integer matrix with end loop."""
    prev, cur = 1, k
    for j, a in enumerate(edges):
        if cur <= 0:
            return False
        last = a if j == len(edges) - 1 else 0
        prev, cur = cur, (k - last) * cur - a * a * prev
    return cur > 0


def adjusted(z, j, h, levels):
    """Apply the change of scale at the midpoint of the neighboring means."""
    y = Q(1)
    if levels is not None and j:
        if j >= levels:
            return 1
        y = Q(levels - j, levels)
        z /= (1 - Q(1, 2 * levels)) * (y - Q(1, 2 * levels))
    # Keep large input denominators out of the h^2-th power.
    short = Q((z * h**6) // 1, h**6)
    return ceil((1 + y) * edge(short, j, h * h) / 2)


def vector(z, h, levels=None):
    """Return D, integer upper numerator k, edge numerators and vertex weights."""
    den = h**4
    edges = [adjusted(Q(z), j, h, levels) for j in range(h)]
    lo, hi = 0, 2 * den + 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if positive(mid, edges):
            hi = mid
        else:
            lo = mid
    k = max(hi, 2 * edges[-1]) + 1
    # Eliminate the lower diagonal of (kI-A)u=D*1, then back substitute.
    diag, rhs = [Q(k)], [Q(den)]
    for j, e in enumerate(edges):
        mult = e / diag[-1]
        diag.append(k - (e if j + 1 == h else 0) - mult * e)
        rhs.append(den + mult * rhs[-1])
    u = [Q(0)] * (h + 1)
    u[-1] = rhs[-1] / diag[-1]
    for j in range(h - 1, -1, -1):
        u[j] = (rhs[j] + edges[j] * u[j + 1]) / diag[j]
    return den, k, edges, tuple(u)


class Grid:
    """Choose a count from a success total. Reuse across observations of length n."""

    def __init__(self, n, step, levels, *, weighted=True, midpoint=True):
        d = Q(step)
        if n < 1 or levels < 1 or not 0 < d * levels < 1:
            raise ValueError("invalid trial count or grid")
        self.n, self.d, self.levels = n, d, levels
        h = depth(n, d, levels) if weighted else 1
        self.weights = (Q(1),)
        if h > 1:
            self.weights = vector(n * d / levels**2, 2 * h, levels if midpoint else None)[3]

    def line(self, i):
        n, d = self.n, self.d
        j, w = self.levels - i - 1, self.weights
        ratio = w[j] / w[j + 1] if j + 1 < len(w) else Q(1)
        size = 4 * self.levels.bit_length()
        yes = log_ratio(Q(i + 1, i), size * n)
        no = log_ratio((1 - i * d) / (1 - (i + 1) * d), size * n)
        return yes + no, n * no - 2 * log_ratio(ratio, size)

    def __call__(self, y):
        if not 0 <= y <= self.n:
            raise ValueError("invalid success count")
        if not y:
            return 0
        i = y // (self.n * self.d)
        if i >= self.levels:
            return self.levels
        if not i:
            return 1
        a, b = self.line(i)
        return i + (y * a > b)
