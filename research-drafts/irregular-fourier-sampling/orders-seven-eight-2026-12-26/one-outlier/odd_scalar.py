"""Certified closed-form adapted-curve test, m=67,...,215."""

import json
from fractions import Fraction
from pathlib import Path
from flint import arb, ctx


def shape_grid():
    a = Fraction(99, 100)
    mu = Fraction(97, 100)

    def r(x):
        return (1 + (1 - (x / a) ** 2) ** 2) / 2

    def N(x):
        return 1 / (1 + x) - x / 2

    for i in range(990):
        l = Fraction(i, 1000)
        h = Fraction(i + 1, 1000)
        negative = (-1 / (1 + h) ** 2 - Fraction(1, 2)) * r(h)
        positive = N(l) * 2 * h / a**2 * (1 - (l / a) ** 2)
        assert negative + positive < 0
        assert (1 + l) * r(h) > mu
        q = max(Fraction(1, 16), N(l) / r(l))
        # After division by u, avoid subtracting nearly equal constants.
        assert (-2 / (1 + h) + 2 * h / a**2 - l**3 / a**4) / (
            2 * r(h)
        ) < Fraction(1, 16)
        z = h * (1 + (1 - l * l) * (1 / a**2 - l * l / (2 * a**4)))
        b = (3 - h * h) / 2 - q * z
        assert b > 0
        J = max(1, (1 + z / mu) / b)
        assert J * J + (1 / mu + J * q) ** 2 < Fraction(31, 10) ** 2
    assert (1 + a) * (1 - 1 / (2 * a * a)) > mu
    assert ((1 - a) / (1 + a) + 1 / a**2 - 1) / (
        2 * a * (1 - 1 / (2 * a * a))
    ) < Fraction(1, 16)
    q = max(Fraction(1, 16), 2 * N(a))
    J = (1 + 1 / (a * mu)) / (1 - q)
    assert J * J + (1 / mu + J * q) ** 2 < Fraction(31, 10) ** 2


def verify_bracket(nu, start, box, sign):
    x = start
    while x < box.lower():
        assert sign * x.bessel_j(nu) > 0
        x += arb(5) / 2
    assert sign * box.lower().bessel_j(nu) > 0
    assert sign * box.upper().bessel_j(nu) < 0


def verify_reference(m, threshold):
    initial = ctx.prec
    ctx.prec = max(512, 8 * m)
    p = arb(m) + arb(1) / 2
    n = 2 * m + 100

    def transform(t):
        term = val = arb(1)
        for k in range(1, n + 1):
            term *= -t * t / (4 * k * (p + k - 1))
            val += term * m / (m + k)
        q = abs(t * t) / (4 * (n + 1) * (p + n))
        assert q < 1
        tail = abs(term) * q / (1 - q)
        return val + arb(0, tail.upper())

    assert transform(threshold.lower()) > 0
    assert transform(threshold.upper()) < 0
    ctx.prec = initial


def verify_one(m, seed):
    alpha, beta, even, B = [arb(x, "1e-7") for x in seed]
    ctx.prec = max(1024, 4 * m)
    p = arb(m) + arb(1) / 2
    A = p * (p - 1)
    assert arb(m - 1) < (arb(m * m) - arb(1) / 4).sqrt()
    assert arb(m - 1) < ((arb(m) - arb(1) / 2) ** 2 - arb(1) / 4).sqrt()
    verify_bracket(arb(m), arb(m - 1), alpha, 1)
    verify_bracket(arb(m), alpha.upper(), beta, -1)
    verify_bracket(arb(m) - arb(1) / 2, arb(m - 1), even, 1)
    assert even < B and B < even + arb.pi()
    verify_reference(m, B)
    assert alpha / B > arb(".99")
    tau = B / p
    F = alpha * alpha - A
    dx = (F / 3 + arb(1) / 2).sqrt()
    dr = F / (2 * A)
    dq = (((F + 3) * F / (2 * A) + 1) / (2 * A - 3)).sqrt()
    fb = tau**2 * (
        p / ((p - arb("1.5")) * (p - arb(".5"))) * dx + tau * p / (p + 1) * dr
    )
    fb1 = tau**2 * (
        tau * 2 * p * p / ((p - arb("1.5")) * (p - arb(".5")) * (p + arb(".5"))) * dx
        + (tau * p / (p + 1) + tau**2 * 2 * p * p / ((p + 1) * (p + 2))) * dr
    )
    ab = (
        tau**2
        * p
        / (p - 1)
        * ((p - 1) / ((p - arb("1.5")) * (p - arb(".5"))) * dx + tau * p / (p - 2) * dr)
    )
    ab1 = (
        tau**2
        * p
        / (p - 1)
        * (
            tau
            * 2
            * p
            * (p - 1)
            / ((p - arb("2.5")) * (p - arb("1.5")) * (p - arb(".5")))
            * dx
            + (tau * p / (p - 2) + tau**2 * 2 * p * p / ((p - 2) * (p - 3))) * dr
        )
    )
    U2 = tau * dq + ab1 + ab * ab / ab1
    U3 = tau * dq + fb1 + fb * fb / fb1
    R = p / (beta**2 - B**2)
    b = B**2 / (p * m)
    W0 = (B**2 - alpha**2) / p
    gamma = (beta**2 - alpha**2) / p
    c0 = (m / p) / (2 * (1 + (1 - A / B**2).sqrt()))
    At = b * dq / 2 + fb

    def res(d):
        return d - R * At / c0 * (W0 - gamma * d * d / (1 + d * d))

    lo, hi = arb(0), arb(1)
    assert res(hi) > 0
    for _ in range(45):
        mid = (lo + hi) / 2
        if res(mid) > 0:
            hi = mid
        else:
            lo = mid
    dmax = hi
    d0 = R * fb
    q0 = ((B**2 - alpha**2 + B**2 * d0 * d0) / A).sqrt()
    ratio = B / (m + 1)
    LB = b * (ratio + 1 / ratio)
    eface = U3 + tau * q0 + LB * d0
    Erate = U2 * dmax + ab * R * eface
    Trate = ab * dmax * p / B**2 + ab * R * (d0 + p / B**2 * (fb + b * d0))
    amin = (alpha / p) ** 2 * (
        1
        + 1 / (2 * (p - 1))
        - F / (2 * (p - 1) * (p + 1))
        - dx * dx * p / ((p - 3) * (p - 2) * (p - 1))
    )
    assert amin > 0
    numer = max(Erate.upper(), (Trate * arb(".97") * b / (1 - arb(1) / m)).upper())
    denom = min(amin.lower(), (alpha / p).lower())
    cert = arb("3.1") * numer / denom
    assert cert < 1, (m, cert)
    return cert.upper()


if __name__ == "__main__":
    ctx.prec = 256
    shape_grid()
    data = json.loads(Path(__file__).with_name("odd_brackets.json").read_text())
    worst = arb(0)
    for m in range(67, 216):
        value = verify_one(m, data[str(m)])
        worst = max(worst, value)
        if m % 25 == 0 or m in (67, 215):
            print(m, float(value), flush=True)
    print("Certified m=67,...,215, maximum", worst.str(14))
