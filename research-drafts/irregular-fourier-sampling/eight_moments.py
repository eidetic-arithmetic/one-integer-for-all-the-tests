"""Recover the two Fourier corrections from short lists of power sums.

All moments and coefficients are rational. Only the final evaluation (and
the comparison with an independently computed SVD) needs mpmath.
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, lcm, prod


def moments(points, weights=None):
    """Through order eight. Use globally normalized points between 0 and 1."""
    if weights is None:
        weights = (1,) * len(points)
    p = [F(0)] * 9
    for x, w in zip(points, weights, strict=True):
        assert 0 <= x <= 1 and w > 0
        v = F(w)
        for i in range(9):
            p[i] += v
            v *= x
    return p


def pair(p):
    """First and second moments of the squared length under pair sampling."""

    def total(r):
        return sum((-1) ** j * comb(r, j) * p[j] * p[r - j] for j in range(r + 1))

    return total(4) / total(2), total(6) / total(2)


def short_pair(p):
    """First moment, and a variance proxy requiring only moments 0 to 4."""

    def central(r):
        return sum(
            comb(r, i) * (-p[1] / p[0]) ** (r - i) * p[i] / p[0] for i in range(r + 1)
        )

    v, u, w = map(central, (2, 3, 4))
    return w / v + 3 * v, w / v - (u / v) ** 2 - v


def four(p):
    """The bivariate generating determinant for the two trial counts."""
    # The normalization removes any common scalar. Clear denominators
    # once for large rational examples, before polynomial multiplication.
    scale = lcm(*(v.denominator for v in p))
    p = [int(v * scale) for v in p]
    mat = []
    for i in range(7):
        a, b, c = p[i : i + 3]
        mat.append({(0, 0): a - 2 * b + c, (1, 0): b - c, (0, 1): b - c, (1, 1): c})
    out = defaultdict(int)
    for perm in permutations(range(4)):
        sign = (-1) ** sum(i > j for i, j in combinations(perm, 2))
        poly = {(0, 0): sign}
        for i, j in enumerate(perm):
            step = defaultdict(int)
            for (h, k), a in poly.items():
                for (s, t), b in mat[i + j].items():
                    step[h + s, k + t] += a * b
            poly = step
        for ij, a in poly.items():
            out[ij] += a
    z = sum(out.values())
    assert z > 0 and min(out.values()) >= 0
    return {ij: F(a, z) for ij, a in out.items()}


def loss(p, q):
    """E[L], E[L^2] for two independent four-point samples."""

    def axes(p):
        v = four(p)
        group = ((1, 3), (2,), range(5))

        def cross(x, y):
            return sum(v[i, j] for i, j in product(group[x], group[y]))

        return cross(0, 2), cross(1, 2), cross(0, 0), cross(1, 1), cross(0, 1)

    a, b, aa, bb, ab = axes(p)
    c, d, cc, dd, cd = axes(q)
    first = a * d + b * c
    second = aa * dd + bb * cc + 2 * ab * cd
    return 1 - first, 1 - 2 * first + second


def by_subsets(x, j):
    """Independent small-case reference using all subsets."""
    rows = list(combinations(x, j))
    w = [prod((b - a) ** 2 for a, b in combinations(r, 2)) for r in rows]
    return list(zip(rows, (v / sum(w) for v in w), strict=True))


def counts(row):
    result = [F(0)] * 5
    for bits in product((0, 1), repeat=4):
        result[sum(bits)] += prod(
            x if b else 1 - x for x, b in zip(row, bits, strict=True)
        )
    return result


def audit(x):
    p = moments(x)
    a = by_subsets(x, 2)
    assert pair(p) == tuple(sum(w * (s - t) ** i for (s, t), w in a) for i in (2, 4))
    assert short_pair(p[:5])[0] == pair(p)[0]
    if len(x) >= 4:
        b = [(counts(row), w) for row, w in by_subsets(x, 4)]
        expected = {
            (i, j): sum(w * c[i] * c[j] for c, w in b)
            for i, j in product(range(5), repeat=2)
        }
        assert expected == four(p)
    return p


def check():
    from mpmath import mp

    from check_fourier import log_squared_volumes, rectangular_matrix

    mp.dps = 180
    critical = 2 * mp.findroot(lambda t: mp.sin(t) - t * mp.cos(t), (4, 5))

    def val(x):
        return mp.mpf(x.numerator) / x.denominator

    def trial(x, y, Q, index=0, scale=1):
        a, b = list(map(val, x)), [Q * val(t) for t in y]
        n = min(len(x), len(y))
        p, q = audit(x), audit(y)
        c = (Q / (2 * mp.pi)) ** 2
        u, w = pair(p)
        v, z = pair(q)
        r = [mp.mpf(1)] * (n + 1)
        r[2] = mp.sqrt(1 - 2 * c * val(u * v) + c * c * val(w * z))
        proxy = mp.sqrt(
            (1 - c * val(u * v)) ** 2 + c * c * val(short_pair(p)[1] + short_pair(q)[1])
        )
        assert mp.mpf("0.01") < proxy / r[2] < 100
        if n >= 4:
            d, e = loss(p, q)
            tau = critical - Q
            r[4] = mp.sqrt(tau * tau + 2 * tau * val(d) + val(e))
        if index:
            assert scale / 10 < r[index] < 20 * scale
        sa, sb = (log_squared_volumes(z, n) for z in (a, b))
        sv = mp.svd(rectangular_matrix(a, b), compute_uv=False)
        raw, corrected = [], []
        for j in range(1, n + 1):
            simple = mp.exp((sa[j] - sa[j - 1] + sb[j] - sb[j - 1]) / 2) / mp.factorial(
                j - 1
            )
            raw.append(sv[j - 1] / simple)
            corrected.append(raw[-1] * r[j - 1] / r[j])
        assert min(corrected) > mp.mpf("0.001") and max(corrected) < 100
        print(
            len(a),
            len(b),
            mp.nstr(Q, 8),
            "raw",
            mp.nstr(raw, 5),
            "corrected",
            mp.nstr(corrected, 5),
        )

    for j in (2, 4, 8, 12):
        h = F(1, 10**j)
        x = [F(0), h, F(1)]
        trial(x, x, 2 * mp.pi, 2, val(h))
        trial(
            [F(0), h, 2 * h, 3 * h, F(1)],
            [F(0), h, 2 * h, 1 - h, F(1)],
            critical,
            4,
            val(h),
        )
    for width in (mp.mpf("0.04"), 2 * mp.pi, mp.mpf(8), critical):
        trial([F(j**2, 64) for j in range(9)], [F(j**3, 216) for j in range(7)], width)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check()
