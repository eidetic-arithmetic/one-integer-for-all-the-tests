"""Exhaust all triples for extremal examples and random three-report games."""

from random import Random


def cost(data):
    return min(x.bit_count() for x in masks(data))


def masks(data):
    if not data:
        yield 0
        return
    for v in masks(data[1:]):
        for w in data[0]:
            yield w | v


def bound(data):
    r = len(data[0])
    s = cost(data)
    c = [cost([row]) for row in data]
    d = [s - cost(data[:i] + data[i + 1 :]) for i in range(3)]
    assert all(0 <= a <= b for a, b in zip(d, c))
    L = sum(d)
    assert 2 * L <= 3 * s
    U = 0
    for m in masks(data):
        if m.bit_count() == s:
            U |= m
    a = U.bit_count()
    if L <= s:
        assert a <= r * s
    else:
        assert a <= 3 * s + (r - 3) * L
    assert a <= r * s + max(0, r - 3) * (s // 2)
    return a, s, L


def triangle(r, t):
    n = 0

    def create(b):
        nonlocal n
        n += b
        return ((1 << b) - 1) << (n - b)

    k = t // 2
    core = [create(k) for i in range(3)]
    rows = [
        [core[j] if j < 3 and j != i else create(k) for j in range(r)] for i in range(3)
    ]
    if t % 2:
        rows[0] = [v | create(1) for v in rows[0]]
    assert n == r * t + (r - 3) * k
    return rows


if __name__ == "__main__":
    rng = Random(93787)
    total = 0
    for r in range(3, 13):
        for t in range(1, 16):
            data = triangle(r, t)
            a, s, L = bound(data)
            assert a == r * t + (r - 3) * (t // 2) and s == t
            total += 1
    assert total == 150
    print(total, "achieve")
    n = 0
    for r in range(2, 7):
        for _ in range(1400):
            z = rng.randint(4, 20)
            D = [
                [rng.getrandbits(z) & rng.getrandbits(z) for _ in range(r)]
                for _ in range(3)
            ]
            a, s, L = bound(D)
            n += L > s
    assert n == 5
    print("L above t on", n, "of 7000 random tables")
