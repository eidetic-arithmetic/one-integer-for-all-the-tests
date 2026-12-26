"""Rigorous finite checks for the odd endpoint spectrum with a midpoint.

Run with python-flint (verified with 0.9.0), Python 3 and assertions
enabled. The exact sign test is shared with balanced_check.py.
The remaining determinants are certified by Arb power series and an
analytic bound for the normalized orbital integral on a complex circle.
"""

from fractions import Fraction
from math import factorial

from flint import arb, arb_mat, arb_series, ctx, fmpz_mpoly_ctx

from balanced_check import negative_discriminant, positive


def ball(exact):
    exact = Fraction(exact)
    return arb(exact.numerator) / exact.denominator


def H(m, t):
    return (-t * t / 4).hypgeom_0f1(arb(m) + arb("0.5"))


def J(m, t):
    return (-t * t / 4).hypgeom([m], [arb(m) + arb("0.5"), m + 1])


def first_root_upper_lower(m, fn):
    a = Fraction(m - 1)
    assert fn(m, ball(a)) > 0
    step = Fraction(1, 4)
    b = a + step
    while fn(m, ball(b)) > 0:
        a, b = b, b + step
    assert fn(m, ball(b)) < 0
    for _ in range(16):
        middle = (a + b) / 2
        value = fn(m, ball(middle))
        if value > 0:
            a = middle
        else:
            assert value < 0
            b = middle
    return a, b


def coarse_upper(m):
    """Rational upper bound from b_m < a_(m+1) + 2/m, for m >= 11."""
    scale = 10000
    low, high = 0, scale * m
    target = (2 * m + 1) * scale**3
    while high - low > 1:
        middle = (low + high) // 2
        if 2 * middle**3 < target:
            low = middle
        else:
            high = middle
    tlo, thi = Fraction(low, scale), Fraction(high, scale)
    return (
        m
        + Fraction(1, 2)
        + Fraction("1.856") * thi
        + Fraction("1.034") / tlo
        + Fraction(2, m)
    )


def balanced_test(m, q, t):
    p = m - 1 - q
    a, A, B = p + Fraction(1, 2), p + 1, q + 1
    d = t - a
    if d <= 0 or 2 * d**3 <= t * q * (q + 1):
        return True
    denominator = d * (t + a)
    numerator = a * q * (q * (t + a) - d)
    return negative_discriminant(A, B, t, denominator, numerator) > 0


def fundamental_coefficients(m, t, length):
    """Taylor coefficients of f(t)=t^(2m) J_m*(t) at the given t."""
    hm = H(m, t)
    hder = -t / (2 * m + 1) * H(m + 1, t)
    c = [
        t ** (2 * m) * J(m, t),
        2 * m * t ** (2 * m - 1) * hm,
        m * t ** (2 * m - 2) * ((2 * m - 1) * hm + t * hder),
    ]
    for j in range(length - 3):
        c.append(
            (
                (2 * m - 2 - j) * (j + 2) * (j + 1) * c[j + 2]
                - t * (j + 1) * c[j + 1]
                - j * c[j]
            )
            / (t * (j + 3) * (j + 2) * (j + 1))
        )
    return c


def preconditioned_vectors(m, n, x, order):
    c = fundamental_coefficients(m, x, 2 * n - 1 + order)
    d = [c[k] * factorial(k) for k in range(len(c))]
    M = arb_mat(n, n, [d[i + j] for i in range(n) for j in range(n)])
    N = M.inv()
    vectors = []
    for j in range(n + order):
        if j < n:
            vectors.append([arb(int(i == j)) for i in range(n)])
        else:
            v = N * arb_mat(n, 1, d[j : j + n])
            vectors.append([v[i, 0] for i in range(n)])
    return M, vectors


def leading_wronskian(m, n):
    product = 1
    falling = 1
    for j in range(n):
        if j:
            falling *= 2 * m - j + 1
        product *= falling * factorial(j)
    return product


def det_series(M):
    determinant = arb_series(1)
    for i in range(len(M)):
        pivot = M[i][i]
        determinant *= pivot
        for j in range(i + 1, len(M)):
            entry = M[j][i] / pivot
            for k in range(i + 1, len(M)):
                M[j][k] -= entry * M[i][k]
    return determinant


def attempt_series(m, n, center, width):
    """Bound the Taylor remainder of the normalized HCIZ integral."""
    x, w = ball(center), ball(width)
    degree = n * (2 * m + 1 - n)
    M, _ = preconditioned_vectors(m, n, x, 0)
    normalized_center = abs(M.det()).abs_lower() / (leading_wronskian(m, n) * x**degree)
    if not normalized_center > 0:
        return False
    for order in range(16, 257, 8):
        radius = arb(order + 1) / n
        if radius <= w:
            continue
        tail = (
            (n * radius).exp()
            * (w / radius) ** (order + 1)
            / ((1 - w / radius) * normalized_center)
        )
        if tail < arb("0.01"):
            break
    else:
        raise ArithmeticError((m, n, center, width, "order"))
    _, columns = preconditioned_vectors(m, n, x, order)
    ctx.cap = order + 1
    weights = [arb(1)]
    for k in range(1, order + 1):
        weights.append(weights[-1] * w / k)
    series_matrix = [
        [
            arb_series([columns[j + k][i] * weights[k] for k in range(order + 1)])
            for j in range(n)
        ]
        for i in range(n)
    ]
    determinant = det_series(series_matrix)
    normalized = determinant * (arb_series([1, w / x]) ** (-degree))
    assert normalized.prec >= order + 1
    coefficient_bound = sum(abs(normalized[k]).abs_upper() for k in range(1, order + 1))
    return coefficient_bound + tail < 1


def cover(m, n, lower, upper):
    stack = [(lower, upper)]
    count = 0
    while stack:
        a, b = stack.pop()
        c, d = (a + b) / 2, (b - a) / 2
        if d < Fraction(1, 65536):
            raise ArithmeticError((m, n, float(a), float(b), "unresolved"))
        passed = d <= Fraction(1, 8) and attempt_series(m, n, c, d)
        if passed:
            count += 1
        else:
            stack.extend(((a, c), (c, b)))
    return count


def large_orders():
    v, u = fmpz_mpoly_ctx.get(("v", "u")).gens()
    n = 7 + v
    h = 500 * n
    unit = h * (1 + u)
    nu = 500 * n**4 * (1 + u)
    T = nu + (1000 * n * n + 750) * (1 + u)
    top = 125 * n * (2 * n**3 - 1)
    split = 250 * n**4 - 3000 * n * n
    checks = (
        (h + 6 * h * u, (72, 24), 1825),
        (split + 7 * h * u, (12, 3), 41),
        (split + top * u, (93, 24), 2350),
    )
    for row, (q, degree, count) in enumerate(checks):
        a = nu - q
        d = T - a
        if row == 1:
            check = T * q * (q + unit) - 2 * d**3
        else:
            numerator = a * q * (q * (2 * a + d) - unit * d)
            denominator = d * (2 * a + d)
            check = negative_discriminant(
                a + unit // 2, q + unit, T, denominator, numerator
            )
        positive(check, degree, count)
    print("Odd symmetric endpoint comparison, m >= 344")


def finite_orders():
    ctx.prec = 768
    wronskians = intervals = largest = 0
    for m in range(3, 344):
        splits = range(1, (m - 1) // 2 + 1)
        if m >= 11:
            upper = coarse_upper(m)
            if all(balanced_test(m, q, upper) for q in splits):
                continue
        lower, _ = first_root_upper_lower(m, H)
        _, upper = first_root_upper_lower(m, J)
        assert 0 < lower < upper
        for q in splits:
            if balanced_test(m, q, upper):
                continue
            for n in (2 * q + 1, 2 * q + 2):
                if n > m:
                    continue
                intervals += cover(m, n, lower, upper)
                wronskians += 1
                largest = max(largest, n)
        print(
            "m",
            m,
            "cumulative Wronskians",
            wronskians,
            "intervals",
            intervals,
            flush=True,
        )
    print("Total Wronskians", wronskians, "intervals", intervals, "largest size", largest)
    assert (wronskians, intervals, largest) == (223, 1784, 23)


if __name__ == "__main__":
    large_orders()
    finite_orders()
