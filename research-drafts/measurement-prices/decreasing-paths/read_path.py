"""Read a monotone path in one or two rounds.

Input a[0] = 1 >= a[1] >= ... >= 0. The oracle receives a tuple of
distinct positive indices and returns the weights there in the same
order. Exact rational weights allow exact planning. The target is
the norm of the tridiagonal matrix with off-diagonal a.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from math import isqrt


@dataclass(frozen=True)
class Cell:
    left: int
    right: int
    radius: int
    count: int


@dataclass
class Reading:
    weights: list
    first: tuple
    second: tuple

    def estimate(self):
        """Numerical largest eigenvalue of the finite surrogate."""
        import numpy as np
        from scipy.linalg import eigh_tridiagonal

        n = len(self.weights)
        return eigh_tridiagonal(
            np.zeros(n + 1), np.array(self.weights, dtype=float),
            select="i", select_range=(n, n), eigvals_only=True
        )[0]

    def enclose(self, bits):
        """Rational interval for the surrogate norm, width at most 2^-bits."""
        low, high = Q(0), Q(2)
        for _ in range(bits + 1):
            x = (low + high) / 2
            # Positive leading minors are equivalent to xI-A positive definite.
            prev, cur = Q(1), x
            for weight in self.weights:
                prev, cur = cur, x * cur - weight * weight * prev
                if cur <= 0:
                    break
            if cur > 0:
                high = x
            else:
                low = x
        return low, high


def scaffold(m):
    """m must be a power of two. All the cells are chosen in advance."""
    if m < 2 or m & (m - 1):
        raise ValueError("use a power of two >= 2")
    for j in range(m):
        yield Cell(j, j + 1, 1, 1)
    for b in range((3 * (m.bit_length() - 1) + 3) // 4):
        radius = m << b
        step = 1 << (2 * b)
        for j in range(radius, 2 * radius, step):
            yield Cell(j, j + step, radius, m >> b)


def band(anchor, y, radius):
    """Band q has upper width 16 * 2^q / radius^2 relative to the anchor."""
    d = (anchor - y) * radius**2 / 16
    if d <= 1:
        return 0
    return ((d.numerator - 1) // d.denominator).bit_length()


def plan(cell, values, rng):
    """Return a subdivision and a sample per piece or None for its left value."""
    a, b, r, k = cell.left, cell.right, cell.radius, cell.count
    if b == a + 1 or rng is None or values[a] == values[b]:
        return [(a, b, None)]
    q, t = (band(values[r], values[i], r) for i in (a, b))
    root = isqrt(k - 1) + 1
    if q != t:
        parts = min(b - a, root)
    else:
        width = Q(16 << q, r**2)
        scale = (k >> (q // 8)) + root * (2 * r.bit_length() + 1)
        parts = min(b - a, 1 + (values[a] - values[b]) * scale // width)
    ends = [a + (b - a) * j // parts for j in range(parts + 1)]
    # A jump across bands gets deterministic left endpoints. For random
    # pieces uniform draws exclude the cell's already known first value.
    pieces = []
    for lo, hi in zip(ends, ends[1:]):
        if q != t:
            pieces.append((lo, hi, lo))
        else:
            begin = max(lo, a + 1)
            if begin < hi:
                pieces.append((begin, hi, rng.randrange(begin, hi)))
    return pieces


def read(m, oracle, *, rng=None):
    """One round if rng=None. Otherwise supply a random.Random instance."""
    cells = list(scaffold(m))
    first = tuple(cell.right for cell in cells)
    known = {0: Q(1)}
    known.update(zip(first, map(Q, oracle(first)), strict=True))
    if any(known[i] < known[j] for i, j in zip((0, *first), first)):
        raise ValueError("weights must be nonincreasing")
    if known[first[-1]] < 0:
        raise ValueError("weights must be nonnegative")
    work = [piece for c in cells for piece in plan(c, known, rng)]
    second = tuple(sorted({j for _, _, j in work if j is not None and j not in known}))
    if second:
        known.update(zip(second, map(Q, oracle(second)), strict=True))
    out = [None] * (first[-1] + 1)
    for a, b, j in work:
        out[a:b] = [known[a if j is None else j]] * (b - a)
    for i, x in known.items():
        out[i] = x
    if out[-1] < 0 or any(a < b for a, b in zip(out, out[1:])):
        raise ValueError("weights must be nonincreasing and nonnegative")
    return Reading(out, first, second)
