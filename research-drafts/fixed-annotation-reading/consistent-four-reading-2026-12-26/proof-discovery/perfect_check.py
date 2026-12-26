"""Independent exact certificate. Construct the un-divided loss accounts symbolically.
Compare maximal-clique values against direct subset tests, then build
each polynomial from the undivided contributions. Use power coefficients
directly and substitute each interval's two endpoints. Requires SymPy and
NumPy. The main certificate in perfect.py uses only the standard library.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, pairwise, product
from math import comb, lcm, prod

import numpy as np
import perfect
from cube_check import maximum, triple_masks
from sympy import QQ
from sympy.polys.rings import ring

R, r, d, p, s = ring("r,d,p,s", QQ)
D = (4, 4, 3, 4)
shape = tuple(x + 1 for x in D)
LOSS = QQ(389001, 10**6)
k = QQ(695, 912)


def U(q, w, j):
    return (4 * q**4, 8 * q**3 * w / 3)[j]


def H(a, b, c):
    return 16 * a * (b**3 + c**3) + 4 * b * c * (b**2 + c**2) / 3


def makeA(i, j, h, mc, extra):
    a, b, c = r, 1 + d, 1 - d
    P, Q = s * p, s * (1 - p)
    m = (2, 3 * c)[mc]
    x = r * P
    G = (
        6 * x**2 + 9 * x**3 + (19 - k) * x**4 / 32 - 21 * x * d**2,
        6 * x**2 + 9 * x**3 + (6 * x**2 - x * (12 + 9 * x) ** 2 / 12) * d**2 - 3 * x**3 * d,
        6 * x**2 * c**2 + 4 * x**3 * m,
    )[min(i, 2)]
    W = (
        3 * r**4
        + Q**4 * U(r, 2, int(i == 3))
        + G
        + 12 * r**3 * P**2 * (1 - P) * m
        + 24 * r**3 * P * Q**2 * c
        + 6 * r**2 * P * Q * c**2
    )
    W += (16 * r**3 * d * P * Q**2, 8 * r**4 * P * Q**3)[extra]
    B0 = 3 * b**4 + s * U(b, a + c, j)
    C0 = 3 * c**4 + s * U(c, a + b, h)
    A0 = W.subs(p, 0)
    return ((1 - s) * H(a, b, c) + A0 + B0 + C0 - LOSS * (a + b + c) ** 4) + (W - A0).exquo(p)


def makeSide(i, j, h, piece):
    x, a, y = r, 2 * d, 2 * (1 - d)
    t = 1 - p
    A0 = 3 * a**4 + s**4 * U(a, x + y, j)
    Y0 = 3 * y**4 + s * U(y, x + a, h)
    coeff = (24 * a + 8 * x * t, 16 * a + 8 * y, 12 * (a + y))[piece]
    W = 3 * x**4 + s * (
        t**4 * U(x, a + y, i)
        + x**3 * p * t * t * coeff
        + 12 * x**3 * a * p * p * (3 - 2 * p)
        + 6 * x * x * a * a * s * p
    )
    X0 = W.subs(p, 0)
    return ((1 - s) * H(a, x, y) + A0 + X0 + Y0 - LOSS * (a + x + y) ** 4) + (W - X0).exquo(p)


def rational(v):
    return F(int(v.numerator), int(v.denominator))


def encode(P):
    coeff = {i: rational(x) for i, x in P.items()}
    assert all(all(0 <= e <= n for e, n in zip(i, D)) for i in coeff)
    den = lcm(*(v.denominator for v in coeff.values()))
    A = np.zeros(shape, dtype=object)
    for i, x in coeff.items():
        A[i] = int(x * den)
    return A, den


@lru_cache(None)
def power_to_bernstein(n, lo, hi):
    # homogenize x^j as (lo+hi*t)^j*(1+t)^(n-j)
    B = []
    for i in range(n + 1):
        row = []
        for j in range(n + 1):
            row.append(
                sum(
                    F(comb(j, k) * comb(n - j, i - k), comb(n, i)) * lo ** (j - k) * hi**k
                    for k in range(max(0, i - n + j), min(i, j) + 1)
                )
            )
        B.append(row)
    den = lcm(*(x.denominator for row in B for x in row))
    return np.array([[int(x * den) for x in row] for row in B], dtype=object), den


def verify(power, base_den, box, depth=0):
    den = base_den
    assert depth < 40
    X = power
    for axis, (n, (l, h)) in enumerate(zip(D, box)):
        B, v = power_to_bernstein(n, l, h)
        X = np.moveaxis(np.tensordot(B, X, axes=(1, axis)), 0, axis)
        den *= v
    smallest = int(X.min())
    if smallest > 0:
        return 1, F(smallest, den), depth
    imin = np.unravel_index(X.argmin(), shape)
    # split on central coordinate of interval of greatest length
    candidates = [j for j, k in enumerate(imin) if 0 < k < D[j]]
    assert candidates, (smallest, imin, box)
    j = max(candidates, key=lambda j: box[j][1] - box[j][0])
    a, b = box[j]
    e = (a + b) / 2
    children = [box[:j] + ((l, h),) + box[j + 1 :] for l, h in ((a, e), (e, b))]
    L, U = [verify(power, base_den, child, depth + 1) for child in children]
    return L[0] + U[0], min(L[1], U[1]), max(L[2], U[2])


def validate_samples(f, args, poly):
    for x in [
        (F(101, 119), F(51, 612), F(71, 103), F(305, 323)),
        (F(6, 5), F(13, 27), F(0), F(77, 199)),
        (F(88831, 100000), F(1, 11234), F(1), F(1)),
    ]:
        a = f(*x, *args)
        b = sum(rational(c) * prod(z**k for z, k in zip(x, row)) for row, c in poly.items())
        assert a == b, (args, x, a, b)


def verify_polynomials():
    counts = 0
    smallest = F(100)
    bands = tuple(F(x) for x in (0, F(19, 20), F(6, 5), F(4, 3), F(31, 10)))
    best = None
    for maker, f, knots, choices in (
        (makeA, perfect.first, bands, list(product(range(2), repeat=4))),
        (makeSide, perfect.side, (bands[0], *bands[-2:]), list(product(range(2), range(2), range(3)))),
    ):
        for i, (l, h) in enumerate(pairwise(knots)):
            box = ((l, h),) + ((F(0), F(1)),) * 3
            certs = 0
            for args in choices:
                p = maker(i, *args)
                validate_samples(f, (i, *args), p)
                power, base_den = encode(p)
                n, v, d = verify(power, base_den, box)
                if v / (2 + h) ** 4 < smallest:
                    smallest = v / (2 + h) ** 4
                    best = (maker.__name__, i, args, n, d)
                certs += n
            counts += len(choices)
            print(maker.__name__, l, h, certs, flush=True)
    print(
        "Independent polynomial positivity count",
        counts,
        "margin",
        smallest,
        float(smallest),
        "at",
        best,
    )


def support(n):
    alln = 1 << (1 << n)
    full = (1 << alln) - 1
    words = []
    for j in range(1 << n):
        block = 1 << j
        rep = full // ((1 << (2 * block)) - 1)
        words.append((rep * ((1 << block) - 1)) << block)
    weights = [0] * (2**n + 1)
    for i in range(alln):
        weights[i.bit_count()] |= 1 << i
    return full, words, weights


tables = {n: support(n) for n in (3, 4)}


def masks(faces):
    n = len(faces)
    full, word, _weight = tables[n]
    adj = [0] * (1 << n)
    valid = full
    for free, face in enumerate(reversed(faces)):
        for a in range(1 << (n - 1)):
            if not ((face >> a) & 1):
                continue
            low = a % (2**free)
            v = low + 2 * (a - low)
            u = v + (1 << free)
            valid &= word[u] | word[v]
            adj[u] |= full ^ word[v]
            adj[v] |= full ^ word[u]
    for i in range(1 << n):
        valid &= adj[i] | (full ^ word[i])
    return valid


def options(mask):
    return tuple(i for i in range(mask.bit_length()) if (mask >> i) & 1)


def best(faces):
    good = masks(faces)
    k = max(k for k, v in enumerate(tables[4][2]) if v & good)
    assert maximum(faces) == k and k <= 11
    return k


def legal3(key):
    return options(masks(tuple(1 if i == j else 6 for i, j in combinations(key, 2))))


def check_local():
    for key in product("ABC", repeat=3):
        assert triple_masks(key) == legal3(key)
    for key in ("AAAA", "AAAB", "AABB", "AABC"):
        rows = product(*(legal3(x) for x in combinations(key, 3)))
        scores = Counter(best(row) for row in rows)
        print(key, scores)


X = legal3("AAB")
T = legal3("ABC")
outside = tuple(product(X, repeat=4))
allchoices = (1 << len(outside)) - 1


@lru_cache(None)
def feasible(owner, coor, ra, rb):
    # x is repeated axis, y,z are other axes ordered cyclically
    ix = lambda a: T[0] if a == 0 else T[1 + (a - 1 - owner) % 3]
    a, b = ix(ra), ix(rb)
    j, k = divmod(coor, 2)
    return sum(1 << i for i, w in enumerate(outside) if maximum((w[j], w[k + 2], a, b)) == 11)


def at(f, owner, i, y, z):
    v = (i, y, z)
    u = tuple(v[(j - owner) % 3] for j in range(3))
    return f[u[0] * 4 + u[1] * 2 + u[2]]


def ok(f):
    for owner in range(3):
        for i, h in combinations_with_replacement((0, 1), 2):
            C = allchoices
            for coord, (y, z) in enumerate(product((0, 1), repeat=2)):
                C &= feasible(owner, coord, at(f, owner, i, y, z), at(f, owner, h, y, z))
                if not C:
                    return False
    return True


def verify_structural():
    counts = Counter()
    for f in product(range(4), repeat=8):
        if not ok(f):
            continue
        axes = [j for j in range(3) if any((f[i] == 0) != (f[i ^ (1 << j)] == 0) for i in range(8))]
        assert len(axes) <= 1
        counts["all" if not any(f) else "some" if axes else "none"] += 1
    print("Doubled two-by-two-by-two feasible assignments, by zero type", counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    check_local()
    verify_structural()
    verify_polynomials()
