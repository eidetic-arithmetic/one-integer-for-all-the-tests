"""One finite obstruction length for all local models on d letters.

Exhaustive. Use only with small parameters. The cache identifies two
lists whose rational linear relations agree after permuting the letters.
"""

from fractions import Fraction
from functools import cache
from itertools import combinations, permutations
from math import gcd, lcm

from systems import add, solve, sub


def primitive(row):
    factor = lcm(*(x.denominator for x in row))
    nums = [int(x*factor) for x in row]
    lead = next((v for v in nums if v), 1)
    scale = (1 if lead > 0 else -1)*gcd(*nums)
    return tuple(v//scale for v in nums) if scale else tuple(nums)


def present(steps):
    """Integral coordinates for the row space of the translated system."""
    a = [list(map(Fraction, r)) for r in zip(*(sub(x, steps[0]) for x in steps))]
    rank = 0
    for i in range(len(steps)):
        j = next((j for j in range(rank, len(a)) if a[j][i]), None)
        if j is None:
            continue
        a[j], a[rank] = a[rank], a[j]
        pivot = a[rank] = [x/a[rank][i] for x in a[rank]]
        for j, row in enumerate(a):
            if j != rank and row[i]:
                a[j] = [x-row[i]*y for x, y in zip(row, pivot)]
        rank += 1
    if not rank:
        return ((0,),)
    return tuple(zip(*(primitive(row) for row in a[:rank])))


def identify(steps):
    return min(map(present, permutations(set(steps))))


def project(steps, vector):
    """Impose one new relation, erasing exactly one rational direction."""
    j = next(i for i, v in enumerate(vector) if v)
    return tuple(tuple(vector[j]*x[i]-v*x[j] for i, v in enumerate(vector) if i != j)
                 or (0,) for x in steps)


def tests(d, labels, states):
    """Return (increment list, reserved count, obstruction) for each test.

    For each ordinary alphabet size m test up to d-m rare classes.
    Only explore distinct ordinary increments. Coalescences are covered
    separately at smaller m. A winning system stays winning when more
    identities hold. A loss at t persists unless two sums at t coincide.
    """
    if min(d, labels, states) < 1:
        raise ValueError("positive alphabet, label and state counts required")
    record = []

    @cache
    def inspect(steps, h):
        if len(steps)+h > labels*states:
            t = 1
        elif len(steps) <= labels:
            t = None
        else:
            t = solve(steps, labels, states, reserve=h).obstruction
        record.append((steps, h, t))
        if t is None or t <= 1 or len(steps[0]) == 1:
            return
        layer = {(0,)*len(steps[0])}
        for _ in range(t):
            layer = {add(x, a) for x in layer for a in steps}
        diffs = {primitive(sub(x, y)) for x, y in combinations(sorted(layer), 2)}
        for v in sorted(diffs):
            child = project(steps, v)
            if len(set(child)) == len(steps):
                inspect(identify(child), h)

    for m in range(1, d+1):
        steps = tuple(tuple(int(i == j+1) for j in range(m-1)) or (0,) for i in range(m))
        for h in range(d-m+1):
            inspect(steps, h)
    inspect.cache_clear()
    return record


def horizon(d, labels, states):
    """Any losing local game on this alphabet loses by the returned depth."""
    return max((t or 1) for _, _, t in tests(d, labels, states))
