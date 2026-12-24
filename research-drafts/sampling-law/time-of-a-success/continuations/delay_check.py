"""Streaming tests and two separate finite controls on the cost of pausing."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import ceil

import numpy as np
from scipy.stats import binom

from last_question import Recorder, near_grid, nearest, parameters, questions
from risk_check import top


def sampler():
    w = [Q(1, d) for d in (8, 64, 512, 12288, 2000000)]
    sampler = questions(w)
    q = next(sampler)
    r = Recorder(w)
    digits = (2, 4, 9)
    means = [digits[i] * parameters(w, i + 1)[0] for i in range(3)]

    def send(time):
        nonlocal q
        assert r.question == q
        label = q.answer(time)
        r.observe(label)
        q = sampler.send(label)

    checks = 0
    old = 0
    for i in range(1, 4):
        step, scale, k = parameters(w, i)
        h = 0
        warm_yes = round(r.warm * means[i - 2]) if i > 1 else 0
        while q.kind == "previous":
            assert q.stage == i and q.answer(i - 1) == 1 and q.answer(i) == 0
            send(i - 1 if h < warm_yes else None)
            h += 1
        assert h**2 >= old * scale and (h == 0 or (h - 1) ** 2 < old * scale)
        old = scale
        limit = ceil(16 * k**4 * scale)
        if i == 3:
            limit = 117760
        yes = round(limit * means[i - 1])
        other = round(limit * sum(means[:i - 1]))
        for t in range(limit):
            assert q.kind == "current" and q.stage == i
            assert q.answer(i) == 1 and q.answer(i + 1) == 0
            send(i if t < yes else 1 if t < yes + other else None)
        assert r.decode(i) == digits[:i]
        assert r.decode(3) == digits[:i] + (0,) * (3 - i)
        for h in range(1, 67):
            for y in range(h + 1):
                a = Q(y, h) / step
                assert near_grid(h, y, step, k) == (abs(a - round(a)) <= Q(1, 100 * k))
                checks += 1
        if i < 3:
            for trial in range(3):
                for _ in range(1 if trial == 0 else 2):
                    assert q.kind == "current"
                    send(None)
                assert r.data == limit + 2 * trial + 1
                assert q.kind == "look ahead" and q.stage == i
                assert q.answer(i) == 0 and q.answer(i + 1) == 1
                send(i if trial < 2 else i + 1)
                if trial < 2:
                    assert r.decode(i) == digits[:i]
                else:
                    assert q.stage == i + 1 and r.used == 0
    assert r.trials**4 <= scale**5 / parameters(w, 2)[1]
    for _ in range(200000):
        i = r.data + 1
        if round(i * means[2]) != r.yes:
            send(3)
        elif round(i * sum(means[:2])) != r.other:
            send(1)
        else:
            send(None)
    assert r.trials**4 > scale**5 / parameters(w, 2)[1]
    assert r.decode(3) == digits
    print("gate comparisons, trials in replay", checks, r.trials)

    legal = []
    for x in product(range(6), range(7), range(24)):
        y = sum(a * parameters(w, j + 1)[0] for j, a in enumerate(x))
        legal.append((y, x))
        assert nearest(w, 3, y) == x
    for (a, u), (b, v) in zip(legal, legal[1:]):
        assert a < b
        assert nearest(w, 3, (2 * a + b) / 3) == u
        assert nearest(w, 3, (a + 2 * b) / 3) == v
        assert nearest(w, 3, (a + b) / 2) in (u, v)
    print("ordered totals checked at and between means", len(legal))



def probes():
    """Expected number of pauses at regularly spaced DATA counts."""
    w, levels, stride = Q(1, 8), 5, 10
    d = w / levels
    tilt, _ = top(float(w), levels)
    print("data count, expected probes under last level and tilted law")
    y = np.zeros(2)
    p = np.array([float(w), tilt])[:, None]
    # At this w/d it is cheap to test all grid points in [0,1].
    for i in range(1, 1001):
        n = i * stride
        a = np.arange(41) * n * 8
        lo = (a - n - 1) // 320
        hi = (a + n) // 320
        y += (binom.cdf(hi, n, p) - binom.cdf(lo, n, p)).sum(axis=1)
        if i in (50, 100, 200, 500, 1000):
            print(n, *np.round(y, 4))
    assert d == Q(1, 40)


def stopped(n, stride, gated):
    """Exact binary Bayes error, p=1/3 or 2/3, with equal priors."""
    # h informative observations, y positives, t pauses actually taken.
    live = Counter({(0, 0): 1})
    left = right = overlap = 0
    for h in range(n + 1):
        new = Counter()
        for (y, t), ways in live.items():
            if (
                h
                and h % stride == 0
                and t + h < n
                and (not gated or 8 * min((3 * y) % h, (-3 * y) % h) <= h)
            ):
                t += 1
            if t + h == n:
                mass = ways * 3 ** (n - h)
                left += mass << (h - y)
                right += mass << y
                overlap += mass << min(y, h - y)
            else:
                new[y, t] += ways
                new[y + 1, t] += ways
        live = new
    assert not live and left == right == 3**n
    return Q(overlap, 2 * 3**n)


def histories():
    print("calendar trials, gated/full, periodic/full, two hypotheses")
    for n in (30, 60, 120, 240):
        full = stopped(n, n + 1, False)
        fixed = stopped(n, 3, False)
        paused = stopped(n, 3, True)
        assert full <= paused <= fixed
        assert fixed == stopped(n - n // 4, n + 1, False)
        print(n, round(float(paused / full), 5), round(float(fixed / full), 5))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    sampler()
    histories()
    probes()
