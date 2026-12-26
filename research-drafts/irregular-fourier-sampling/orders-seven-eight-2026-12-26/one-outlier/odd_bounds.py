"""Rational checks for odd.cpp, including the boxes touching the reference zero."""

from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import re


def series(m, a, z, mode):
    """0F1(a;-z^2/4), with the optional m/(m+j) weight."""
    term = Q(1)
    partial = Q(0)
    for j in range(51):
        if mode == "bessel":
            partial += term
        else:
            value = term * m / (m + j)
            if mode == "value":
                partial += value
            elif mode == "slope":
                partial += value * (2 * j) / z
            else:
                assert mode == "extra"
                partial += value / (2 * m + 1 + 2 * j)
        term *= -z * z / (4 * (j + 1) * (a + j))
    assert 7 < z < 13 and a >= 4
    assert 15 * abs(term) < Q(1, 10**39)
    return partial


def literals(key):
    src = Path(__file__).with_name("odd.cpp").read_text()
    return [int(x) for x in re.search(key + r"\[\]=\{([^}]+)\}", src)[1].split(",")]


def check():
    eps = Q(1, 2**16)
    error = Q(1, 10**39)
    for m, bound, radius in zip(
        range(4, 9), literals("ceilings"), literals("local"), strict=True
    ):
        n = 2 * m + 1
        z = bound * eps
        a = m + Q(1, 2)
        # Third zeros for H_m and second zeros for order m.
        assert (z - 5 * Q(314, 200)) ** 2 < m * (m - 1)
        assert (z - 1 - 3 * Q(314, 200)) ** 2 < m * m - Q(1, 4)
        assert series(m, a, z, "bessel") < -error
        assert series(m, m + 1, z - 1, "bessel") > error
        assert series(m, a, z, "value") < -error
        assert series(m, a, z - eps, "value") > error
        assert 2 * z < (2 * (4 if m <= 6 else 5) - 1) * Q(314, 100)
        c = (-series(m, a, z, "slope") - eps - error) / (n - 1)
        d = series(m, a, z, "extra") - eps / n - error
        assert c > 0 and d > 0
        r = Q(radius, 1000) + eps
        assert (
            r * r * ((1 + Q(1, n - 1)) ** 2 / c**2 + 1 / d**2)
            < 4 * n * n * (n + 1) ** 2
        )
        print(f"m={m} floor(2^16 b_m)={bound-1} radius={radius}/1000")

    exp_upper = sum(Q(1, factorial(k)) for k in range(8)) + Q(9, 8 * factorial(8))
    assert exp_upper**13 < 450000
    assert Q(13**97, factorial(97)) < Q(1, 2**145)
    assert 2 * Q(19 * 96 * 450000, 2**68) + Q(2, 2**145) + Q(1, 2**40) < Q(8, 2**40)
    print("All root, derivative, and fixed-point allowances passed")


if __name__ == "__main__":
    check()
