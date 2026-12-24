"""Exact Fourier determinant certificate for every n >= 16 (python-flint)."""

from collections import Counter, defaultdict
from math import comb, isqrt, prod

from flint import fmpz_mat, fmpz_poly

from cosine_moments import C, content, partitions, terms

START = 16
BINS = 10
SCALE = 10**7


def coefficients():
    """Collect all parts equal to two, keeping their common variance."""
    n = fmpz_poly([START, 1])
    common = Counter()
    for lam in partitions(10):
        common |= content(lam)
    assert common.total() == 27

    def expand(counts):
        return prod((n + j) ** k for j, k in counts.items())

    den = C * expand(common)
    fields = defaultdict(fmpz_poly)
    for d in range(0, 11, 2):
        for factors, items in terms(d):
            assert factors <= common
            rem = expand(common - factors)
            for p, q, b in items:
                u, v = len(p), len(q)
                key = (tuple(i for i in p if i > 2), tuple(i for i in q if i > 2), u, v)
                fields[key] += b * n ** (u + v) * rem
    for poly in fields.values():
        assert poly.degree() <= den.degree()
    return den, fields


def ranges(p):
    """Bounds on the core, in units 1/SCALE, on each variance interval."""
    result = []
    for i in range(BINS):
        # v >= i/BINS, sqrt(1-v) <= t/SCALE
        t = 1 + isqrt((BINS - i) * SCALE**2 // BINS)
        top = 1
        for r in p:
            if r == 3:
                top *= 2 * t
            else:
                top *= ((4 * BINS - 3 * i) * SCALE // BINS) * (SCALE + t) ** (r - 4)
        shift = sum(max(1, r - 3) for r in p)
        upper = (SCALE * top + SCALE**shift - 1) // SCALE**shift
        if all(r % 2 == 0 for r in p):
            k = sum(p) // 2 - len(p)
            lower = SCALE * i**k // BINS**k
        elif all(p.count(r) % 2 == 0 for r in p if r % 2 and r != 3):
            # Reflect each list to have nonnegative third moment.
            lower = 0
        else:
            lower = -upper
        result.extend([(lower, upper)] * 6)
    return result


def check():
    den, fields = coefficients()
    # Transform both variance variables to degree five Bernstein
    # coefficients on subintervals. Common factor 10 * BINS^5.
    factor = 10 * BINS**5
    rows = fmpz_mat(
        [
            [
                sum(
                    comb(r, j)
                    * comb(t, j)
                    * (10 // comb(5, j))
                    * i ** (t - j)
                    * BINS ** (5 - t)
                    for j in range(min(r, t) + 1)
                )
                for t in range(6)
            ]
            for i in range(BINS)
            for r in range(6)
        ]
    )
    bycore = defaultdict(dict)
    for (p, q, u, v), poly in fields.items():
        bycore[p, q][u, v] = poly
    side = 6 * BINS
    bound = [[0] * (side**2) for _ in range(den.degree() + 1)]
    for (p, q), terms_pq in bycore.items():
        low = []
        high = []
        for x in ranges(p):
            for y in ranges(q):
                a = [s * t for s in x for t in y]
                low.append(min(a))
                high.append(max(a))
        for k, values in enumerate(bound):
            data = fmpz_mat(6, 6)
            for (u, v), poly in terms_pq.items():
                data[u, v] = poly[k]
            if data.is_zero():
                continue
            grid = (rows * data * rows.transpose()).entries()
            for j, num in enumerate(grid):
                values[j] += num * (low[j] if num >= 0 else high[j])
    weakest = 10**6
    for k, values in enumerate(bound):
        total = den[k] * (factor * SCALE) ** 2
        assert total > 0
        weakest = min(weakest, min(values) * 10**6 // total)
        assert 100 * min(values) > total
    print("dimension and variance coefficients", len(bound) * side**2)
    print("lower bound in millionths, rounded down", weakest)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("The certificate requires Python assertions.")
    check()
