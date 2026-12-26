"""Exact checks for the polynomial-size programs in linear-memory.tex."""

from fractions import Fraction
from itertools import accumulate, combinations_with_replacement, product
from math import ceil, floor


def advance(rows):
    """Apply the two-mark matrix via partial sums along each row."""
    prefixes = [list(accumulate(row)) for row in rows]
    d = len(rows)
    return [[prefixes[j][d - 1 - j - i] for j in range(d - i)] for i in range(d)]


def bracket(d=400, steps=30):
    rows = [[1] * (d - i) for i in range(d)]
    for _ in range(steps):
        rows = advance(rows)
    new = advance(rows)
    ratios = [Fraction(v, u) for old, nxt in zip(rows, new, strict=True)
              for u, v in zip(old, nxt, strict=True)]
    lo = min(ratios) / (d + 2)
    hi = max(ratios) / d
    print(f"Two-mark constant, outward rounded: {floor(1000000 * lo)}/10^6"
          f" < gamma_2 < {ceil(1000000 * hi)}/10^6")
    assert Fraction(47955, 100000) < lo < hi < Fraction(48196, 100000)


def states(d, t):
    if not t:
        yield ()
    else:
        for i in range(d):
            for z in states(d - i, t - 1):
                yield (i, *z)


def paths(d, z, length):
    if not length:
        yield ()
    else:
        for i in range(d - sum(z)):
            for tail in paths(d, (*z[1:], i), length - 1):
                yield (i, *tail)


def piece(d, z):
    caps = tuple(d - sum(z[i:]) for i in range(len(z)))
    return {x for x in combinations_with_replacement(range(1, d + 1), len(z))
            if all(a <= b for a, b in zip(x, caps, strict=True))}


def check_pieces():
    count = splits = 0
    for d, t in product(range(2, 8), range(1, 5)):
        for z in states(d, t):
            current = piece(d, z)
            words = set(paths(d, z, t))
            assert current == {tuple(accumulate(i, initial=1))[1:] for i in words}
            halved = {tuple(x // 2 for x in word) for word in words}
            assert halved <= words and len(halved) * 2**t >= len(current)
            expanded = {tuple(sorted((*x, j))) for x in current for j in range(1, d + 1)}
            for i in range(d - sum(z)):
                after = {tuple(r - i for r in y[1:]) for y in expanded if y[0] == i + 1}
                assert after == piece(d, (*z[1:], i))
                splits += 1
            assert max(x[0] for x in expanded) == d - sum(z)
            count += 1
    print(f"{count} pieces, {splits} child sets and all equal-length paths")


if __name__ == "__main__":
    check_pieces()
    bracket()
