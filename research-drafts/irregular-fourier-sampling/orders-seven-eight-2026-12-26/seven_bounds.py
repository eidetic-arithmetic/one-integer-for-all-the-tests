from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import comb, factorial, prod
from pathlib import Path
import re

from seven_subdivisions import collocation, invert, lines, transforms

ROOT_DIGITS = (
    "14628840391932841424147874414790867682303891478031249938152250607018666439303648043956"
)
ROOT_DENOMINATOR = 10 ** (len(ROOT_DIGITS) - 2)
U = [Q(j, 16) for j in (0, 1, 4, 8, 12, 15, 16)]


def add(a, b):
    return [x + y for x, y in zip(a + [0] * len(b), b + [0] * len(a))][:
        max(len(a), len(b))
    ]


def multiply(a, b):
    result = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i + j] += x * y
    return result


def scale(a, b):
    return [x * b for x in a]


def evaluate(a, t):
    return sum(x * t**i for i, x in enumerate(a))


def bernstein(degree, a):
    return [sum(a[i] * Q(comb(j, i), comb(degree, i))
                for i in range(min(j + 1, len(a)))) for j in range(degree + 1)]


def interpolation_bounds():
    z = invert(collocation(6, U))
    given = Path(__file__).with_name("seven.cpp").read_text()
    literal = given.split("B[sides][sides] = {")[1].split("};")[0]
    matrix = list(map(int, re.findall(r"-?\d+", literal)))
    assert matrix == [727650 * value for row in z for value in row]
    assert max(sum(map(abs, row)) for row in z) < 47

    lebesgue_bounds = []
    for k in range(32):
        x = [Q(k, 32), Q(1, 32)]
        cardinal = []
        nodal = [Q(1)]
        for t in U:
            nodal = multiply(nodal, add(x, [-t]))
            polynomial = [Q(1)]
            for s in U:
                if s != t:
                    polynomial = multiply(polynomial, scale(add(x, [-s]), 1 / (t-s)))
            cardinal.append(polynomial)
        signed_sum = [Q(0)]
        for p in cardinal:
            signed_sum = add(signed_sum, scale(p, 1 if evaluate(p, Q(1, 2)) > 0 else -1))
        local_lebesgue = max(bernstein(7, signed_sum))
        lebesgue_bounds.append(local_lebesgue)
        b = [1]
        xp = one_minus_xp = [Q(1)]
        for _ in range(6):
            xp = multiply(xp, x)
            one_minus_xp = multiply(one_minus_xp, add([1], scale(x, -1)))
        b = add(add(b, scale(xp, -1)), scale(one_minus_xp, -1))
        for p, q in zip(bernstein(7, nodal), bernstein(7, b), strict=True):
            assert abs(p) <= Q(92, 100000) * q
    assert max(lebesgue_bounds) < Q(211, 100)

    for old, new in ((6, 4), (4, 3), (3, 3)):
        h, r = transforms(old, new)
        assert max(sum(map(abs, row)) for row in h) < Q(11, 10)
        assert max(sum(map(abs, row)) for row in r) < Q(1, 2)
    assert Path(__file__).with_name("seven_subdivisions.inc").read_text().splitlines() == list(lines())
    return lebesgue_bounds


def moment(k, n, d):
    return sum(comb(d, j) * Q(-k, n)**(d-j) *
               prod(Q(k + t, n + t) for t in range(j))
               for j in range(d + 1))


def budgets():
    sixth = Q(246, 1000000)
    eighth = Q(448, 10000000)
    for k in (1, 2, 3):
        assert moment(k, 7, 6) < sixth
        assert moment(k, 7, 8) < eighth
    seventh = Q(105, 1000000)
    assert seventh**2 > sixth*eighth

    C = Q(92, 100000) / factorial(7)
    L = Q(211, 100)
    for top, width, shape, aperture in (
        (12, Q(3), Q(261, 1000000), Q(363, 1000000)),
        (Q(1463, 100), Q(2629, 1000), Q(128, 100000), Q(145, 1000000)),
    ):
        eps = C * (top * Q(3, 7))**7
        unamplified = C * (top * Q(1, 2))**7 * seventh * (1 + eps)**4
        assert unamplified * L * (1 + L**5) / 2 < shape
        assert C * width**7 * Q(12, 7)**5 * Q(3, 49) < aperture

    assert Q(2 * 47**11 + sum(47**j for j in range(11)), 2**94) < Q(1, 10**9)


def shape_factors():
    grid = (0, 1, 4, 8, 12, 15, 16, 17, 20, 24, 28, 31, 32)
    for free in combinations_with_replacement(grid, 5):
        knots = (0, *free, 32)
        differences = [knots[j] - knots[i] for j in range(7) for i in range(j)]
        repetitions = differences.count(0)
        denominator = prod(x for x in differences if x)
        assert 32**(21-repetitions) * 15**repetitions < 2**69 * denominator


def rounding_allowances():
    e_upper = sum(Q(1, factorial(k)) for k in range(6)) + Q(7, 6*factorial(6))
    assert e_upper < Q(11, 4)
    assert e_upper**14 < 2**21
    assert Q(14**201, factorial(201)) < Q(1, 2**487)
    assert Q(1 + 200*2**21, 2**512) + Q(1, 2**487) < Q(1, 2**483)
    assert Q(5040 * 7 * 2**7) < 2**23
    eta = Q(1, 2**320)
    delta = (2 + sum(5**(j+1)*5*6**j for j in range(6))) * eta
    assert delta < Q(1, 2**289)
    assert Q(24883200, 9**21) < 1
    factor_error = (2**138 + 2**70)*eta
    assert factor_error < 2**140*eta
    volume_error = (2**139 * 2**23 * delta +
                    2**13 * (2**140 * eta + 2**138*4*eta) +
                    2 * (Q(1, 10**84) + Q(1, 2**512)))
    assert volume_error < Q(1, 2**120)
    assert 727650 * 47 * 2 * 2**94 < 2**127


def odd_zero():
    source = Path(__file__).with_name("seven.cpp").read_text()
    assert ROOT_DIGITS in source and ROOT_DENOMINATOR == 10**84
    x0 = int(ROOT_DIGITS)
    for offset in (0, 1):
        z = Q(x0 + offset, 2 * ROOT_DENOMINATOR)
        sine = sum((-1)**k * z**(2*k+1) / factorial(2*k+1) for k in range(101))
        cosine = sum((-1)**k * z**(2*k) / factorial(2*k) for k in range(101))
        value = (z*z-8)*cosine - 5*z*sine + 8
        error = abs(z*z-8)*z**202/factorial(202) + 5*z*z**203/factorial(203)
        assert (-1)**offset * value > error


if __name__ == "__main__":
    interpolation_bounds()
    budgets()
    shape_factors()
    rounding_allowances()
    odd_zero()
    print("Order-seven rational interpolation, moment, and root checks passed")
