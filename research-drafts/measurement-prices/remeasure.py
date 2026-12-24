"""Adaptive repetition at the optimal worst price for a real weighted sum.

User supplies read(i). Each return has absolute error at most radii[i],
except for at most e arbitrary returns in total. All target weights are
positive. Negate a coordinate and its readings for a negative coefficient.
For exact comparisons use integers or fractions.Fraction.
"""
from bisect import insort
from dataclasses import dataclass
from fractions import Fraction
from math import inf


@dataclass(frozen=True)
class Result:
    estimate: object
    lower: object
    upper: object
    cost: object
    reports: tuple


def validate(weights, radii, prices, e, slack):
    if not weights or len(weights) != len(radii) or len(weights) != len(prices):
        raise ValueError("one weight, radius and price per coordinate")
    if min(radii) < 0 or min(weights) <= 0 or min(prices) <= 0 or slack < 0:
        raise ValueError("positive weights and prices, nonnegative radii and slack")
    if not isinstance(e, int) or e < 0:
        raise ValueError("nonnegative integer error count required")


def plan(weights, radii, prices, e, slack=0):
    """Return optimal total cost, expensive coordinates in order, rest."""
    validate(weights, radii, prices, e, slack)
    order = sorted(range(len(prices)), key=prices.__getitem__, reverse=True)
    ceiling = max((prices[i] for i in order if weights[i]*radii[i] > slack),
                  default=0)
    extra = ceiling
    tail = 0
    for i in reversed(order):
        extra = max(extra, prices[i]-tail)
        tail += prices[i]
    return ((e+1)*tail+e*extra, [i for i in order if prices[i] > ceiling],
            [i for i in order if prices[i] <= ceiling])


def compatible(row, radius, skips):
    """Extremes at one coordinate. row is sorted. Omit at most skips."""
    n = len(row)-skips
    if n <= 0:
        return -inf, inf
    lo, hi = inf, -inf
    for j in range(skips+1):
        a, b = row[j+n-1]-radius, row[j]+radius
        if a <= b:
            lo, hi = min(lo, a), max(hi, b)
    return lo, hi


def bounds(rows, weights, radii, e):
    """Sharp range of the weighted sum over all explanations of this record."""
    old = [(0, 0)]
    for row, weight, radius in zip(rows, weights, radii):
        new = [(inf, -inf)]*(e+1)
        for lost in range(e+1):
            a, b = compatible(row, radius, lost)
            if a > b:
                continue
            for j, (x, y) in enumerate(old[:e+1-lost]):
                if x > y:
                    continue
                c, d = new[lost+j]
                new[lost+j] = min(c, x+weight*a), max(d, y+weight*b)
        old = new
    lo, hi = min(a for a, _ in old), max(b for _, b in old)
    if lo > hi:
        raise ValueError("no explanation with the supplied error allowances")
    return lo, hi


def collect(read, weights, radii, prices, e, slack=0):
    """Read until the clean radius plus slack is guaranteed. No unknown input needed."""
    _, early, rest = plan(weights, radii, prices, e, slack)
    rows = [[] for _ in weights]
    q = e

    def ask(i):
        insort(rows[i], read(i))

    for i in early:
        for j in range(q+1):
            ask(i)
        while True:
            lo, hi = compatible(rows[i], radii[i], q)
            if lo > hi:
                raise ValueError("too many incompatible reports")
            if hi-lo <= 4*radii[i]:
                break
            ask(i)
        q -= len(rows[i])-(q+1)
        assert q >= 0
    for i in rest:
        for j in range(q+1):
            ask(i)
    for _ in range(q if rest else 0):
        scores = [(weights[i]*(rows[i][q]-rows[i][-q-1]), -i) for i in rest]
        spread, neg = max(scores)
        if not spread:
            break
        ask(-neg)
    return tuple(tuple(row) for row in rows)


def recover(read, weights, radii, prices, e, slack=0):
    """Return midpoint, sharp endpoints, cost and sorted replies."""
    rows = collect(read, weights, radii, prices, e, slack)
    lo, hi = bounds(rows, weights, radii, e)
    cost = sum(len(r)*p for r, p in zip(rows, prices))
    assert cost <= plan(weights, radii, prices, e, slack)[0]
    assert hi-lo <= 2*(sum(w*r for w, r in zip(weights, radii))+slack)
    return Result((lo+hi)*Fraction(1, 2), lo, hi, cost, rows)
