#!/usr/bin/env python3
"""HC79–80. Decode a closed interval of a probability into a range of record ranks."""
from __future__ import annotations

import json
from fractions import Fraction as Q
from itertools import product
from math import prod


def orbit(initial=(1, 1, 1), k=2, last=10):
    y = list(map(Q, initial))
    assert k >= 2 and min(y) > 0
    while len(y) <= last:
        Y, Z = y[-2]**k, y[-1]**k
        y.append((1 + Y + Z + Y**2*Z + Y*Z**2 + 2*Y**2*Z**2) / y[-3])
    return [1 / (1 + x) for x in y]


class Record:
    """Input contains two known subsequent weights beyond the last active time."""

    def __init__(self, t):
        assert len(t) >= 3 and min(t) > 0 and sum(t) < 1
        assert all(a >= 8*b for a, b in zip(t, t[1:]))
        self.L = [a // (b + 4*c) for a, b, c in zip(t, t[1:], t[2:])]
        self.delta = [a / l for a, l in zip(t, self.L)]
        self.count = prod(l+1 for l in self.L)
        assert all(b + 4*c <= d <= 2*b for b, c, d in zip(t[1:], t[2:], self.delta))
        assert all(d-sum(t[i+1:-2]) > self.delta[-1] for i, d in enumerate(self.delta[:-1]))
        self.gap = self.delta[-1]
        self.bits = (2 * self.gap.denominator // self.gap.numerator).bit_length()

    def encode(self, digits):
        assert len(digits) == len(self.L)
        assert all(isinstance(x, int) and 0 <= x <= l for x, l in zip(digits, self.L))
        return sum(x*d for x, d in zip(digits, self.delta))

    def unrank(self, rank):
        assert 0 <= rank < self.count
        out = []
        for l in reversed(self.L):
            rank, x = divmod(rank, l+1)
            out.append(x)
        return list(reversed(out))

    def predecessor(self, value):
        """Greatest rank with probability <= value, plus whether equality holds."""
        if value < 0:
            return -1, False
        rank = 0
        for l, delta in zip(self.L, self.delta):
            digit = min(l, value // delta)
            rank = rank*(l+1) + digit
            value -= digit*delta
        return rank, value == 0

    def interval(self, lower, upper):
        if upper < lower:
            raise ValueError("reversed endpoints")
        lo, eq = self.predecessor(lower)
        hi, _ = self.predecessor(upper)
        return range(lo + (not eq), hi+1)


def finite():
    # Exhaustive small superdecreasing witness for the same digit rule.
    toy = Record([Q(1, 10*8**j) for j in range(5)])
    values = [toy.encode(x) for x in product(*(range(l+1) for l in toy.L))]
    assert len(values) == toy.count == 216
    assert min(b-a for a, b in zip(values, values[1:])) == toy.gap
    points = sorted(values + [(a+b)/2 for a, b in zip(values, values[1:])] + [-1, 1])
    # Closed singletons, adjacent intervals and long intervals.
    checks = 0
    for j, a in enumerate(points):
        for h in [0, 1, 2, 3, 29, 157]:
            if j+h < len(points):
                b = points[j+h]
                assert list(toy.interval(a, b)) == [i for i, v in enumerate(values) if a <= v <= b]
                checks += 1
    return {"records": len(values), "closed_intervals": checks}


def test(initial):
    t = orbit(initial)
    tail = t[3:]
    record = Record(tail)
    q = record.count
    assert Q(2, 2**record.bits) < record.gap <= Q(2, 2**(record.bits-1))
    ranks = [0, 1, q//3, q//2, q-2, q-1]
    for r in ranks:
        digits = record.unrank(r)
        value = record.encode(digits)
        assert record.predecessor(value) == (r, True)
        assert record.interval(value, value) == range(r, r+1)
        epsilon = Q(1, 2**record.bits)
        for shift in (-epsilon, Q(0), epsilon):
            assert record.interval(value+shift-epsilon, value+shift+epsilon) == range(r, r+1)
    # Shared midpoint and the value strictly between adjacent records.
    z = record.gap/2
    assert record.interval(z, z) == range(0)
    assert record.interval(0, 2*z) == range(2)
    assert record.interval(-1, 1) == range(q)
    assert record.interval(1, 2) == range(0)
    lower_bits = (2*(q-1)).bit_length()
    assert record.bits >= lower_bits
    return {
        "initial": initial,
        "indices_inclusive": [3, 8],
        "population_bit_lengths": [l.bit_length() for l in record.L],
        "records_bit_length": q.bit_length(),
        "packing_lower_fractional_bits": lower_bits,
        "optimum_fractional_bits": record.bits,
        "excess_bits": record.bits-lower_bits,
        "tested_ranks": len(ranks),
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    print(json.dumps({
        "finite_weight_example": finite(),
        "orbit_examples": [test(initial) for initial in [(1, 1, 1), (1, 2, 1)]],
    }, sort_keys=True, indent=2))
