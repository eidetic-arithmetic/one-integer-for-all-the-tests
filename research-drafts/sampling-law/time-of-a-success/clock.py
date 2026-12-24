"""Exact design, prices and decoding for a rare-event record. Zero-based indices."""

from fractions import Fraction as Q
from math import isqrt


def _shift(x, y, scale):
    return tuple(u - scale * v for u, v in zip(x, y, strict=True))


def _nearest(x, upper):
    return max(0, min(upper, (2 * x.numerator + x.denominator) // (2 * x.denominator)))


def _soft(x):
    # 8 / ceil(8 sqrt(x)). No real-arithmetic or precision parameter.
    y = 64 * x
    return Q(8, isqrt((y.numerator - 1) // y.denominator) + 1)


def design(weights, k, *, randomize=True):
    """Minimize the squared interval bound. Return its value, cuts and rows.

    Supply the weights of the H active times only. Each pair (a,b) in the
    returned partition includes both endpoints. The rows are probability
    vectors with at most k columns. Labels are numbered from zero.
    """
    w = tuple(map(Q, weights))
    h = len(w)
    if (
        h == 0
        or k <= 0
        or min(w) <= 0
        or any(w[i] < 8 * w[i + 1] for i in range(h - 1))
    ):
        raise ValueError("positive weights falling by at least eight and k >= 1 needed")
    k = min(k, h)
    best = [None] + [((w[0] / v) ** 2, ((0, b),)) for b, v in enumerate(w)]
    for parts in range(2, k + 1):
        last = best
        best = [None] * (h + 1)
        for b in range(parts - 1, h):
            score, a = min(
                (max(last[a][0], (w[a] / w[b]) ** (1 if randomize else 2)), a)
                for a in range(parts - 1, b + 1)
            )
            best[b + 1] = (score, (*last[a][1], (a, b)))
    score, groups = best[h]
    labels = []
    for j, (a, b) in enumerate(groups):
        for i in range(a, b + 1):
            row = [Q(0)] * k
            p = _soft(w[i] / w[b]) if j and randomize else Q(1)
            row[0] = 1 - p
            row[j] += p
            labels.append(tuple(row))
    return score, groups, tuple(labels)


class Clock:
    """A fixed horizon n, one label distribution per time, two extra weights."""

    def __init__(self, weights, labels):
        w = tuple(map(Q, weights))
        p = tuple(tuple(map(Q, row)) for row in labels)
        n = len(p)
        if n == 0 or len(w) != n + 2 or min(w) <= 0 or w[0] > Q(1, 8):
            raise ValueError("n times and n+2 positive weights starting at most 1/8")
        if any(w[i] < 8 * w[i + 1] or w[i] ** 3 < w[i + 1] ** 2 for i in range(n + 1)):
            raise ValueError("need w[i+1] <= min(w[i]/8, w[i]^(3/2))")
        if any(len(row) != len(p[0]) or sum(row) != 1 or min(row) < 0 for row in p):
            raise ValueError(
                "label rows must be probability vectors of the same length"
            )
        self.w = w[:n]
        self.p = p
        self.L = tuple(w[i] // (w[i + 1] + 4 * w[i + 2]) for i in range(n))
        self.d = tuple(v / m for v, m in zip(self.w, self.L, strict=True))
        self.mass = self.image(self.L)
        self.J = w[n - 1] * self.dot(p[-1], p[-1])
        self.adjacent = self.J * self.d[-1] ** 2 / w[n - 1]
        self.gap_squared = self.adjacent
        self.carry = None
        self.shift = None
        if n >= 2:
            scale = self.d[-2] / self.d[-1]
            center = scale * self.dot(p[-2], p[-1]) / self.dot(p[-1], p[-1])
            self.shift = _nearest(center, self.L[-1])
            v = _shift(p[-2], p[-1], self.shift / scale)
            self.carry = self.d[-2] ** 2 * self.dot(v, v)
            self.gap_squared = min(self.gap_squared, self.carry)

    def dot(self, x, y):
        return sum(
            (u * v / s for u, v, s in zip(x, y, self.mass, strict=True) if s),
            start=Q(0),
        )

    def image(self, digits):
        """Expected success masses, extended linearly to signed differences."""
        out = [Q(0)] * len(self.p[0])
        for x, d, row in zip(digits, self.d, self.p, strict=True):
            for j, p in enumerate(row):
                out[j] += x * d * p
        return tuple(out)

    def decode(self, empirical):
        """Decode the successful label frequencies, divided by ALL trials.

        Use the most common decoded whole record across independent batches
        for higher confidence. No grid enumeration is used.
        """
        y = tuple(map(Q, empirical))
        if len(y) != len(self.mass) or sum(y) > 1 or min(y) < 0:
            raise ValueError("need nonnegative label frequencies summing to at most 1")
        if any(z and not m for z, m in zip(y, self.mass, strict=True)):
            raise ValueError("a zero-probability label was observed")
        prefix = []
        n = len(self.d)
        tail = sum(self.w)
        for i in range(n - 2):
            tail -= self.w[i]
            # Choose the nearest midpoint of a possible residual interval.
            m = _nearest((sum(y) - tail / 2) / self.d[i], self.L[i])
            prefix.append(m)
            y = _shift(y, self.p[i], self.d[i] * m)

        def last(z):
            c = self.dot(z, self.p[-1]) / (
                self.d[-1] * self.dot(self.p[-1], self.p[-1])
            )
            return _nearest(c, self.L[-1])

        if n == 1:
            return (last(y),)
        mid = sum(y) // self.d[-2]
        candidates = {max(0, min(self.L[-2], mid + j)) for j in (-1, 0, 1)}
        choices = []
        for x in candidates:
            z = _shift(y, self.p[-2], x * self.d[-2])
            k = last(z)
            r = _shift(z, self.p[-1], k * self.d[-1])
            choices.append((self.dot(r, r), x, k))
        _, x, k = min(choices)
        return (*prefix, x, k)
