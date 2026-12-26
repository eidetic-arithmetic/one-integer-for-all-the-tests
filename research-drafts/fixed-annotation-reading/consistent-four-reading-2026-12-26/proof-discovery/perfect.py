"""Exact short checker for complete tripartite templates perfect on all three-color sets."""

from fractions import Fraction as Q
from functools import cache
from itertools import combinations, pairwise, product
from math import comb, lcm, prod

from cube_check import maximum, triple_masks

COST = Q(695, 912)
TARGET = Q(389001, 10**6)
BANDS = (0, Q(19, 20), Q(6, 5), Q(4, 3), Q(31, 10))
X = (22, 24, 103, 105)
T = (22, 60, 90, 102, 104)


def local():
    assert tuple(triple_masks(z) for z in ("AAA", "AAB", "ABC")) == ((1, 22), X, T)
    # AAB and AAC precede the two rainbow masks in AABC.
    for l, r in product(range(5), repeat=2):
        good = {(x, y) for x, y in product(X, repeat=2) if maximum((x, y, T[l], T[r])) == 11}
        if l == r == 4:
            assert not good
        if l == r == 0:
            assert good == {(24, 105), (105, 24)}
        if 4 not in (l, r) and (1 in (l, r) or min(l, r) > 0):
            assert good == ({(22, 105), (105, 22)} if 1 in (l, r) else {(105, 105)})
    for n in range(5):
        assert 11 - maximum((1,) * n + (22,) * (4 - n)) == (4, 3, 4, 7, 7)[n]
    for w, mask in enumerate((1, 22)):
        for row in product(X, repeat=3):
            loss = 11 - maximum((mask,) + row)
            repeats = sum(i == j != 105 for i, j in combinations(row, 2))
            assert 3 * loss >= 2 * repeats and loss >= w - sum(i != 105 for i in row)
            if set(row) <= {22, 105}:
                k = row.count(22)
                assert loss == (3 if k == 3 else 0 if k == 0 else 1) + (w == (k in (0, 3)))
            if set(row) <= {24, 105}:
                k = row.count(24)
                assert loss == ((0, 1, 4, 4), (1, 0, 1, 4))[w][k]
    # AABB, with ABB in the last two faces.
    for row in product(X, repeat=4):
        loss = 11 - maximum(row[:2] + tuple({22: 22, 24: 66, 103: 61, 105: 105}[i] for i in row[2:]))
        assert loss >= 0
        if set(row) <= {22, 105}:
            assert (loss == 0) == (row == (105,) * 4)
            if row[2:] == (105, 105) and row[0] == row[1]:
                assert loss == (row[0] == 22)
        if set(row) <= {24, 105} and row[0] == row[1] and row[2] == row[3]:
            assert loss == 3 * (row == (24,) * 4)


def universal_zero():
    # Difference times 300 after a=x+y+z, b=y+z, c=z. Degree four in each
    # variable, so evaluating at five values per variable proves the identity.
    for x, y, z in product(range(5), repeat=3):
        a, b, c = x + y + z, y + z, z
        diff = (
            900 * (a**4 + b**4 + c**4)
            + 2100 * (c * (a**3 + b**3) + b * c**3)
            + 1080 * b**3 * c
            + 125 * (a**3 * (b - c) + b**3 * (a - c))
            - 117 * (a + b + c) ** 4
        )
        assert diff == (
            783 * x**4
            + 2789 * x**3 * y
            + 4296 * x**3 * z
            + 2967 * x * x * y * y
            + 9051 * x * x * y * z
            + 5382 * x * x * z * z
            + 356 * x * y**3
            + 1377 * x * y * y * z
            - 1122 * x * y * z * z
            - 2611 * x * z**3
            + 178 * y**4
            + 1998 * y**3 * z
            + 2118 * y * y * z * z
            + 118 * y * z**3
            + 603 * z**4
        )
    assert 600 + 3000 <= 5382 and 1122 <= 2 * 600 and 2611**2 <= 4 * 3000 * 600


def passive(v, w, l):
    return 8 * v**3 * w / 3 if l else 4 * v**4


def exceptional(a, b, c):
    return 16 * a * (b**3 + c**3) + 4 * b * c * (b * b + c * c) / 3


def first(r, d, p, s, band, j, k, cheap, extra):
    # A contributes the slope. Also covers all slopes when no rainbow is 22.
    b, c = 1 + d, 1 - d
    t = 1 - p
    m = 3 * c if cheap else 2
    z = 3 * (r**4 + b**4 + c**4) - passive(r, 2, band == 3) * s**4 * t * (1 + t + t * t)
    z += s * (passive(b, r + c, j) + passive(c, r + b, k)) + (1 - s) * exceptional(r, b, c)
    z += (
        12 * r**3 * s * s * p * (1 - s * p) * m
        + 24 * r**3 * s**3 * t * t * c
        + 6 * r * r * s * s * t * c * c
    )
    z += 8 * r**4 * s**4 * t**3 if extra else 16 * r**3 * d * s**3 * t * t
    # G(r*s*p,d)/p after cancelling p, including its polynomial value at zero.
    a = r * s
    if band == 0:
        z += 6 * a * a * p + 9 * a**3 * p * p + (19 - COST) / 32 * a**4 * p**3 - 21 * a * d * d
    elif band == 1:
        z += (
            6 * a * a * p
            + 9 * a**3 * p * p
            + (6 * a * a * p - a * (12 + 9 * a * p) ** 2 / 12) * d * d
            - 3 * a**3 * p * p * d
        )
    else:
        z += 6 * a * a * p * c * c + 4 * a**3 * p * p * m
    return z - TARGET * (2 + r) ** 4


def side(r, d, p, s, upper, j, k, piece):
    # B or C contributes the slope, r is its mass in units where the others sum to 2.
    a, y = 2 * d, 2 - 2 * d
    t = 1 - p
    m = (24 * a + 8 * r * t, 16 * a + 8 * y, 12 * (a + y))[piece]
    z = 3 * (r**4 + a**4 + y**4) + s**4 * passive(a, r + y, j) + s * passive(y, a + r, k)
    z += (1 - s) * exceptional(a, r, y)
    z += s * (
        -passive(r, 2, upper) * t * (1 + t + t * t)
        + r**3 * t * t * m
        + 12 * r**3 * a * p * (3 - 2 * p)
        + 6 * r * r * a * a * s
    )
    return z - TARGET * (2 + r) ** 4


DEG = (4, 4, 3, 4)
INDICES = tuple(product(*(range(n + 1) for n in DEG)))


@cache
def grid(dim):
    idx = tuple(i for i, t in enumerate(INDICES) if t[dim] == 0)
    stride = prod(n + 1 for n in DEG[dim + 1 :])
    return [[i + j * stride for j in range(DEG[dim] + 1)] for i in idx]


@cache
def interpolation(n):
    # Lagrange polynomials at i/n, homogeneous Bernstein coefficients.
    columns = []
    for i in range(n + 1):
        p = [Q(1)]
        for j in range(n + 1):
            if i == j:
                continue
            p = [((n - j) * x - j * y) / (i - j) for x, y in zip([0] + p, p + [0])]
        columns.append([x / comb(n, j) for j, x in enumerate(p)])
    den = lcm(*(x.denominator for col in columns for x in col))
    return [[int(x * den) for x in row] for row in zip(*columns)]


@cache
def bisection(n, side):
    rows = []
    for i in range(n + 1):
        if side == 0:
            rows.append([comb(i, j) << (n - i) for j in range(n + 1)])
        else:
            rows.append([comb(n - i, n - j) << i for j in range(n + 1)])
    return rows


def transform(x, dim, M):
    y = [0] * len(x)
    for line in grid(dim):
        for j, row in zip(line, M):
            y[j] = sum(x[k] * p for k, p in zip(line, row))
    return y


def certify(x, steps=(0, 0, 0, 0)):
    tiny = min(x)
    if tiny > 0:
        return 1
    i = INDICES[x.index(tiny)]
    scores = [k * (n - k) << (30 - u) for k, n, u in zip(i, DEG, steps)]
    if max(steps) >= 30 or max(scores) == 0:
        raise ArithmeticError(steps, i, tiny)
    dim = scores.index(max(scores))
    steps = tuple(u + (j == dim) for j, u in enumerate(steps))
    return sum(certify(transform(x, dim, bisection(DEG[dim], bit)), steps) for bit in [0, 1])


def run(f, knots, options):
    for band, (lo, hi) in enumerate(pairwise(knots)):
        points = [(lo + (hi - lo) * Q(i, 4), Q(j, 4), Q(k, 3), Q(l, 4)) for i, j, k, l in INDICES]
        counts = []
        for key in options:
            vals = [f(*pt, band, *key) for pt in points]
            den = lcm(*(v.denominator for v in vals))
            x = [int(v * den) for v in vals]
            for dim, n in enumerate(DEG):
                x = transform(x, dim, interpolation(n))
            try:
                counts.append(certify(x))
            except ArithmeticError:
                print("FAIL", f.__name__, band, key)
                raise
        print(f.__name__, lo, hi, sum(counts), counts, flush=True)


def verify():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    local()
    universal_zero()
    assert 3 * 31**4 > TARGET * 51**4
    run(first, BANDS, list(product(range(2), repeat=4)))
    run(side, (0, Q(4, 3), Q(31, 10)), list(product(range(2), range(2), range(3))))


if __name__ == "__main__":
    verify()
