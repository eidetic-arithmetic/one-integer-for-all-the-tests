"""Independent finite checks for the sample and design arguments."""

import sys
from fractions import Fraction as Q
from itertools import combinations, pairwise, product
from math import log2
from pathlib import Path
from random import Random

from clock import Clock, design

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "checks"))
from check_orbit_record import orbit


def squared(v, weights):
    return sum(x**2 / u for x, u in zip(v, weights, strict=True) if u)


def direct_difference(c, difference):
    # Direct enumeration uses centered counts including exact endpoints.
    high = [(a + x) // 2 for x, a in zip(difference, c.L, strict=True)]
    low = [u - x for x, u in zip(difference, high, strict=True)]
    assert all(
        0 <= min(u, v) <= max(u, v) <= m for u, v, m in zip(high, low, c.L, strict=True)
    )

    def probabilities(digits):
        pairs = [
            [Q(m, limit), Q(1) - Q(m, limit)]
            for m, limit in zip(digits, c.L, strict=True)
        ]
        return [
            sum(w * row[j] * r[b] for w, row, r in zip(c.w, c.p, pairs, strict=True))
            for b in range(2)
            for j in range(len(c.mass))
        ]

    x, y = probabilities(high), probabilities(low)
    delta = [a - b for a, b in zip(x, y, strict=True)]
    norm = squared(delta[: len(c.mass)], c.mass)
    denominators = [a + b for a, b in zip(x, y, strict=True)]
    assert squared(delta, denominators) <= 3 * norm
    return norm


def check_decode(c, rng):
    count = 0
    for digits in product(*(range(x + 1) for x in c.L)):
        y = c.image(digits)
        assert c.decode(y) == digits
        # Perturb in every used coordinate. This is a legal frequency
        # vector and the tested inequalities are sufficient for decoding.
        for scale in (1, -1):
            z = [
                max(Q(0), x + scale * rng.randrange(1, 6) * c.d[-1] * mass / 16)
                for x, mass in zip(y, c.mass, strict=True)
            ]
            err = [x - y0 for x, y0 in zip(z, y, strict=True)]
            assert abs(sum(err)) < c.w[-1] / 4
            assert 4 * squared(err, c.mass) < c.gap_squared
            assert c.decode(z) == digits
        count += 1
    return count


def samples():
    rng = Random(769381)
    w = [Q(1, x) for x in [8, 64, 512, 12288, 2000000]]
    totals = diffs = rows = 0
    for n in range(1, 4):
        grids = {
            design(w[:n], k, randomize=r)[2]
            for k in range(1, n + 1)
            for r in (False, True)
        }
        grids.add(tuple((Q(0), Q(1, 2), Q(1, 2)) for _ in range(n)))
        for _ in range(2):
            rows_unsorted = []
            for _ in range(n):
                a, b = sorted(rng.choices(range(8), k=2))
                rows_unsorted.append((Q(a, 7), Q(b - a, 7), Q(7 - b, 7)))
            grids.add(tuple(rows_unsorted))
        for p in sorted(grids):
            c = Clock(w[: n + 2], p)
            totals += 1
            best = None
            for z in product(*(range(-v, v + 1) for v in c.L)):
                first = next((v for v in z if v), 0)
                if first > 0:
                    d = direct_difference(c, z)
                    diffs += 1
                    best = d if best is None else min(best, d)
            assert best == c.gap_squared
            rows += check_decode(c, rng)
    print(
        "channels, distinct differences up to sign per channel, decoded records",
        totals,
        diffs,
        rows,
    )


def ratio(w, cuts, rnd):
    values = []
    first = 0
    for j, end in enumerate((*cuts, len(w))):
        s = w[first] / w[end - 1]
        values.append(s if j and rnd else s * s)
        first = end
    return max(values)


def information(w, a):
    masses = [0] * len(a[0])
    for width, row in zip(w, a, strict=True):
        masses = [m + u * width for m, u in zip(masses, row, strict=True)]
        yield width * squared(row, masses)


def coverings():
    # Compare interval dynamic programming with direct partition enumeration
    # and test the lower bound against every small stochastic matrix.
    grids = partitions = channels = 0
    for h in range(1, 8):
        for e in product((3, 6), repeat=h - 1):
            w = [Q(1, 8)]
            for power in e:
                w.append(w[-1] / 2**power)
            for rnd in (True, False):
                for k in range(1, h + 1):
                    cost, g, a = design(w, k, randomize=rnd)
                    values = [
                        ratio(w, c, rnd) for c in combinations(range(1, h), k - 1)
                    ]
                    partitions += len(values)
                    assert (
                        min(values) == cost == ratio(w, [v + 1 for _, v in g[:-1]], rnd)
                    )
                    assert 9 * cost * min(information(w, a)) ** 2 >= 1
                    grids += 1
                    if h <= 4 and k <= 3:
                        D = 2 if rnd else 1
                        rows = [
                            tuple(Q(j, D) for j in indices)
                            for indices in product(range(D + 1), repeat=k)
                            if sum(indices) == D
                        ]
                        for choices in product(rows, repeat=h):
                            z = min(information(w, choices))
                            assert z * z * cost <= (64 if rnd else 1) ** 2
                            channels += 1
    print(
        "designs, interval partitions, stochastic matrices", grids, partitions, channels
    )


def carries():
    # An almost canceled unit increment on the second count. Its tiny
    # residue lands in the first label even though the last uses only B.
    for b in (9, 12, 18, 30, 60):
        u = Q(1, 2**b)
        v = u**2
        r = v**2
        d = v + 4 * r
        w = [Q(1, 8), d / u, v, r, r * r]
        a = v / d
        c = Clock(w, [(1, 0), (1 - a, a), (0, 1)])
        assert c.d[1] == d and c.shift == c.L[-1]
        assert c.carry == (4 * r) ** 2 / c.mass[0]
        assert c.adjacent == c.d[-1] ** 2 / (u + v)
        assert c.carry < c.adjacent
        full = Clock(w, design(w[:3], 3)[2])
        assert full.gap_squared == full.adjacent
        lo = (0, 1, 0)
        hi = (0, 0, c.L[-1])
        assert c.decode(c.image(lo)) == lo and c.decode(c.image(hi)) == hi
        print("carry exponent, log2 penalty", b, round(log2(c.adjacent / c.carry), 3))


def log_inverse(x):
    return round(log2(x.denominator) - log2(x.numerator), 3)


def actual():
    for initial in [(1, 1, 1), (1, 2, 1)]:
        w = orbit(initial)[3:]
        assert len(w) == 8 and all(y <= x**4 for x, y in pairwise(w))
        print("orbit", initial)
        for k in (1, 2, 3, 6):
            price, cuts, p = design(w[:-2], k)
            assert price == (w[0] / w[6 - k]) ** 2
            at = []
            for n in range(1, 7):
                c = Clock(w[: n + 2], p[:n])
                assert c.gap_squared == c.adjacent
                at.append(log_inverse(c.gap_squared))
                for digits in [c.L, tuple(a // 2 for a in c.L)]:
                    assert c.decode(c.image(digits)) == digits
            print(k, cuts, at)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    samples()
    coverings()
    carries()
    actual()
