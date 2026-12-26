"""Numerical check of the reciprocal-time integral against confluent determinants."""

from mpmath import mp


def volume(times, u):
    n = len(u)
    matrix = mp.matrix(n)
    for j, t in enumerate(times):
        r = times[:j].count(t)
        for k, y in enumerate(u):
            matrix[j, k] = (mp.j * y) ** r * mp.exp(mp.j * t * y) / mp.factorial(r)

    def delta(x):
        return mp.fprod(b - a for j, b in enumerate(x) for a in x[:j] if b != a)

    k = mp.fprod(mp.factorial(r) for r in range(n))
    return k * mp.det(matrix) / (mp.j ** (n * (n - 1) // 2) * delta(times) * delta(u))


def check(order, ys, times):
    n = len(ys)
    u = [y - mp.fsum(ys) / n for y in ys]
    t = list(map(mp.mpf, times))
    a, b, c = [1 / x for x in t]
    grid, weights = mp.gauss_quadrature(order, "legendre")

    def integral(f, lo, hi):
        half = (hi - lo) / 2
        return half * mp.fsum(w * f(lo + half * (1 + x)) for w, x in zip(weights, grid))

    def end(k, s):
        if k == 0 or k == n:
            return 1
        return volume([0] * (n - k) + [s] * k, u)

    def ratio(j, v):
        return end(j - 1, 1 / v) * end(j + 1, 1 / v) / end(j, 1 / v) ** 2

    left = volume([0] * (n - 3) + t, u)
    right = mp.fprod(end(1, s) for s in t)
    if a == b:  # With two equal top knots the first corner has one fixed eigenvalue.
        value = ratio(1, a) * integral(
            lambda y: ratio(1, y) * integral(lambda v: ratio(2, v), y, a), c, a
        )
        right *= 2 * value / (a - c) ** 2
    else:

        def row(x):
            def inner(y):
                return ratio(1, y) * integral(lambda v: ratio(2, v), y, x)

            return ratio(1, x) * integral(inner, c, b)

        right *= 2 * integral(row, b, a) / ((a - b) * (b - c) * (a - c))
    print("order", n, "times", times, "absolute error", mp.nstr(abs(left - right), 6))
    assert abs(left - right) < mp.mpf("1e-16")


if __name__ == "__main__":
    mp.dps = 42
    check(12, [0, mp.mpf("0.17"), 1], [4, 5, 6])
    check(12, [0, mp.mpf("0.04"), mp.mpf("0.41"), 1], [4, 5, 6])
    check(18, [0, mp.mpf("0.09"), mp.mpf("0.11"), mp.mpf("0.63"), 1], [4, 4, 6])
