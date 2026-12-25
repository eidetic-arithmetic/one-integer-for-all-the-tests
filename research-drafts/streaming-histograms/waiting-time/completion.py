"""A single binary decision that forces prefix records to retain likelihoods.

Inputs in this file are counts of each mark, not ordered words. All
histories of the same length are compared. Use positive rational
entries only. The tests in completion_check.py also enumerate words.
"""

from bisect import bisect_right
from dataclasses import dataclass
from fractions import Fraction
from math import prod


def histograms(d, t):
    if d < 1 or t < 0:
        raise ValueError("need positive dimension and nonnegative length")
    if d == 1:
        yield (t,)
        return
    for i in range(t + 1):
        for tail in histograms(d - 1, t - i):
            yield (i,) + tail


def counts(x, d):
    x = tuple(x)
    if len(x) != d or any(type(k) is not int or k < 0 for k in x):
        raise ValueError("need a count for every column")
    return x


def add(x, y):
    return tuple(a+b for a, b in zip(x, y, strict=True))


def likelihoods(rows, x):
    return tuple(prod(p**k for p, k in zip(row, x, strict=True)) for row in rows)


@dataclass(frozen=True)
class Question:
    """Guess whether row zero generated the observations."""
    laws: tuple
    prior: tuple
    target: tuple

    def margin(self, z):
        z = counts(z, len(self.target))
        w = tuple(a*b for a, b in zip(self.prior, likelihoods(self.laws, z)))
        return w[0]-sum(w[1:])

    def suffix(self, x, y):
        """Find one common suffix giving strict opposite choices, or None."""
        x, y = (counts(z, len(self.target)) for z in (x, y))
        if sum(x) != sum(y) or any(max(i, j) > k for i, j, k in
                                  zip(x, y, self.target)):
            raise ValueError("compare equal lengths inside the target box")
        for z in (x, y):
            tail = tuple(k-i for k, i in zip(self.target, z))
            if self.margin(add(x, tail))*self.margin(add(y, tail)) < 0:
                return tail
        return None


def question(rows, target):
    """Normalize each row. Test ALL prefixes contained in target.

    A height bound on the ratios avoids enumerating any prefixes.
    """
    laws = []
    target = tuple(target)
    d = len(target)
    if not d:
        raise ValueError("empty alphabet")
    target = counts(target, d)
    for row in rows:
        w = tuple(map(Fraction, row))
        if len(w) != d or min(w) <= 0:
            raise ValueError("need positive rows on the given marks")
        laws.append(tuple(a/sum(w) for a in w))
    if len(laws) < 2:
        raise ValueError("need at least two rows")
    laws = tuple(laws)
    m = len(laws)-1
    height = 1
    for row in laws[1:]:
        ratios = tuple(a/b for a, b in zip(row, laws[0]))
        # Numerator and denominator before reduction for a ratio
        # of two prefixes. The exponent difference has size <= n.
        height = max(height, prod(max(r.numerator, r.denominator)**n
                                  for r, n in zip(ratios, target)))
    gap = Fraction(1, 2*m*height**2)
    full = likelihoods(laws, target)
    weights = ((1+gap/2)/full[0],) + tuple(1/(m*p) for p in full[1:])
    return Question(laws, tuple(a/sum(weights) for a in weights), target)


def sums(scores, length):
    """Possible integer scores after exactly length marks."""
    values = {0}
    for _ in range(length):
        values = {v+a for a in scores for v in values}
    return sorted(values)


def threshold(scores, early, late):
    """Find a cut between T and T+1 separating all unequal early scores.

    A test answers yes iff the final sum is <= T. The suffix may
    depend on the pair of scores. None certifies that no cut works.
    """
    a = tuple(scores)
    if (not a or any(type(i) is not int for i in a) or
            min(early, late) < 0):
        raise ValueError("need integer scores and nonnegative lengths")
    first = sums(a, early)
    if len(first) == 1:
        return first[0]+late*min(a)
    later = sums(a, late)
    gaps = sorted(zip(first, first[1:]), key=lambda xy: xy[1]-xy[0])
    if len(gaps) > len(later):
        return None

    def works(t):
        for x, y in gaps:
            # Largest suffix value with x+b <= t must also have t < y+b.
            j = bisect_right(later, t-x)
            if not j or later[j-1] <= t-y:
                return False
        return True

    # A successful threshold can be decreased to a left endpoint
    # without losing an interval. A unit interval fixes T on its own.
    x, y = gaps[0]
    starts = (x,) if y == x+1 else first[:-1]
    candidates = sorted({v+b for v in starts for b in later})
    return next((t for t in candidates if works(t)), None)


def least_length(scores, early):
    """Fewest later marks for which some threshold works."""
    a = tuple(sorted(set(scores)))
    for late in range((len(a)-1)*early+1):
        t = threshold(a, early, late)
        if t is not None:
            return late, t
    raise AssertionError("the box completion bound failed")


def first_cut(scores):
    """A strict cut for one early mark and floor((d-1)/2) later ones.

    Repeated scores count only once. Use rational scores.
    """
    a = sorted(set(map(Fraction, scores)))
    d = len(a)
    if d < 2:
        raise ValueError("need two different scores")
    k = min(range(d-1), key=lambda i: a[i+1]-a[i])
    if d % 2 or k % 2 == 0:
        return (a[k]+a[k+1])/2 + sum(a[1:k+1:2]) + sum(a[k+2::2])
    # Cover the three middle gaps together. Reflect if the left is wider.
    sign = 1
    if a[k]-a[k-1] > a[k+2]-a[k+1]:
        a = [-x for x in reversed(a)]
        k = d-2-k
        sign = -1
    center = 2*a[k] + (a[k+1]-a[k])/2
    return sign*(center + sum(a[1:k-1:2]) + sum(a[k+3::2]))
