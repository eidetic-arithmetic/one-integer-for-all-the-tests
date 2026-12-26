"""Finite arithmetic for Eight.md. No optimizer or floating point in the checks."""

from fractions import Fraction
from itertools import combinations, product
from math import prod


def sign(x, w):
    return (-1) ** (x & w).bit_count()


def one_level():
    # Average directly on six-bit labels, translating the first to zero.
    # Both label coordinates appear only through their XOR differences.
    labels = range(64)
    table = [sign(v >> 3, v & 7) if v & 7 else 0 for v in labels]
    assert sum(table) == 0
    cycle = clique = 0
    for u, v, w in product(labels, repeat=3):
        c = table[u] * table[u ^ v] * table[v ^ w] * table[w]
        cycle += c
        clique += c * table[v] * table[u ^ w]
    return Fraction(cycle, 64**3), Fraction(clique, 64**3)


def moment_by_partition(edges, moment):
    """Condition on all top group indices and integrate their characters."""
    total = 0
    for y in product(range(8), repeat=4):
        xor = [0] * 4
        internal = 0
        for i, j in edges:
            xor[i] ^= y[i] ^ y[j]
            xor[j] ^= y[i] ^ y[j]
            internal += y[i] == y[j]
        if any(xor):
            continue
        if internal == len(edges):
            total += moment
        elif internal == 0:
            total += 1
        else:
            # Two independent centered inner signs have mean product zero.
            assert len(edges) == 6 and sorted(map(y.count, set(y))) == [2, 2]
    return total / Fraction(8**4)


def rigid():
    indices = range(8)
    for i, j, k in product(indices, repeat=3):
        if len({i, j, k}) == 3:
            completions = []
            for l in set(indices) - {i, j, k}:
                s = sum(prod(sign(x, i ^ t) for t in (j, k, l)) for x in indices)
                if s:
                    assert s == 8
                    completions.append(l)
            assert completions == [i ^ j ^ k]
    # Both polynomials have degree at most three.
    for c in range(4):
        left = 21 * (c**3 - 1) - 73 * (5*(c-1)*(c-2) - 9*(c-1))
        assert left == (c-1)*(c-8)*(21*c-176)
    assert 21*8 < 176 < 21*9


def verify():
    from lift import deficit, verify as verify_previous
    _, previous = verify_previous()
    rigid()
    cycle, clique = one_level()
    assert (cycle, clique) == (Fraction(7, 512), Fraction(42, 512))
    c, k = cycle * Fraction(512, 511), clique * Fraction(512, 511)
    assert moment_by_partition([(0, 1), (1, 2), (2, 3), (3, 0)], c) == c
    assert moment_by_partition(list(combinations(range(4), 2)), k) == k
    gain = 5*k - 9*c
    assert gain == Fraction(21, 73)
    a = Fraction(285407, 10**6)
    bound = 11 - deficit(a) + a**4 * gain / 32
    assert bound == Fraction(2478706166013970901909180459, 233600000000000000000000000)
    assert previous < Fraction(10610899683, 10**9) < bound
    return bound


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    print("Four-reading lower bound", verify())
