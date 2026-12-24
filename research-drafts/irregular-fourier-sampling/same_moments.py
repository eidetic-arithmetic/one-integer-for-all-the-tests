"""Exact moment collisions for distinct, unweighted Fourier grids.

Rather than materializing the (very long) grids, sum over digit classes.
One small independent enumeration checks the aggregation formula.
"""

from fractions import Fraction as F
from itertools import combinations
from math import comb, gcd, lcm, prod

from eight_moments import loss, moments, pair, short_pair


def side_weights(k, h):
    knots = [i * h for i in range(2 * k - 2)] + [F(1, 2), 1 - h, F(1)]
    w = [abs(1 / prod(x - y for y in knots if y != x)) for x in knots]
    common = lcm(*(a.denominator for a in w))
    totals = [int(a * common) for a in w]
    divisor = gcd(*totals)
    weights = [a // divisor for a in totals]
    assert sum(weights[::2]) == sum(weights[1::2])
    return [(knots[i::2], weights[i::2]) for i in (1, 0)]


def noise_sums(base):
    # Nine digits. Up to eight moments are identical in every class.
    n = base**9
    sums = [n]
    for i in range(1, 9):
        t = n ** (i + 1) - sum(comb(i + 1, r) * sums[r] for r in range(i))
        assert t % (i + 1) == 0
        sums.append(t // (i + 1))
    return [F(s, n ** (i + 1)) for i, s in enumerate(sums)]


def verify_classes():
    for base in (2, 3):
        n = base**9
        raw = [[0] * 9 for _ in range(base)]
        for j in range(n):
            k, total = j, 0
            for _ in range(9):
                k, v = divmod(k, base)
                total += v
            for i in range(9):
                raw[total % base][i] += j**i
        for row in raw:
            assert [F(v * base, n ** (i + 1)) for i, v in enumerate(row)] == noise_sums(
                base
            )


def distinct(side, base, eta):
    nodes, weights = side
    assert max(weights) <= base and 0 < eta < F(1, 4)
    assert all((b - a) * (1 - 3 * eta) > eta for a, b in combinations(nodes, 2))
    centers = [eta + (1 - 3 * eta) * x for x in nodes]
    p = moments(centers, weights)
    noise = noise_sums(base)
    size = base**8
    # Each complete class contributes size times the same moments.
    return [
        size * sum(comb(j, s) * p[j - s] * eta**s * noise[s] for s in range(j + 1))
        + 1
        + int(j == 0)
        for j in range(9)
    ]


def costs(p, k, h):
    if k == 4:
        return loss(p, moments([0, h, 1 - h, 1]))[1]
    q = moments([0, h, 1])
    a, b = pair(p)
    c, d = pair(q)
    raw = 1 - 2 * a * c + b * d
    u, v = short_pair(p[:5])
    w, z = short_pair(q[:5])
    proxy = (1 - u * w) ** 2 + v + z
    assert raw / 100 < proxy < 100 * raw
    return raw


def check():
    verify_classes()
    for k in (2, 4):
        for j in (2, 4, 6, 8, 10):
            h = F(1, 10**j)
            sides = side_weights(k, h)
            base = max(max(w) for x, w in sides)
            assert base > 1
            p, q = [distinct(side, base, h**6) for side in sides]
            assert p[: 2 * k] == q[: 2 * k] and p[2 * k] != q[2 * k]
            a, b = [costs(v, k, h) for v in (p, q)]
            assert 5 * h * h < a < 200 * h * h and h < b < 4 * h
            print(
                "index",
                k,
                "h",
                h,
                "length digits",
                len(str(int(p[0]))),
                "A/h²",
                float(a / h**2),
                "B/h",
                float(b / h),
                "ratio",
                float(b / a) ** 0.5,
            )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check()
