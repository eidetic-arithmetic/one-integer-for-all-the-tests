"""Rational enclosures for the order-nine and order-ten endpoint tests."""

from fractions import Fraction as Q
from math import factorial, isqrt, prod
from pathlib import Path
from sys import path
import re

root = Path(__file__).resolve().parent.parent
path.insert(0, str(root / "order-eight"))
path.insert(0, str(root))
from orbital_moments import moment as trace_moment
from seven_bounds import U, interpolation_bounds, moment
from seven_subdivisions import collocation, invert

source = Path(__file__).with_name("endpoints.cpp").read_text()
numbers = dict((int(n), int(a)) for n, a in re.findall(r'End(\d+)\("(\d+)"', source))
assert set(numbers) == {9, 10}


def check_roots():
    for n, N in numbers.items():
        for offset in (0, 1):
            z = Q(N + offset, 2 * 10**82)
            sine = sum(
                (-1) ** k * z ** (2 * k + 1) / factorial(2 * k + 1) for k in range(101)
            )
            cosine = sum(
                (-1) ** k * z ** (2 * k) / factorial(2 * k) for k in range(101)
            )
            if n == 9:
                a, b, c = z**3 - 33 * z, 9 * z * z - 48, 48
            else:
                a, b, c = z**4 - 45 * z * z + 105, 10 * z**3 - 105 * z, 0
            value = a * sine + b * cosine + c
            error = abs(a) * z**203 / factorial(203) + abs(b) * z**202 / factorial(202)
            assert (-1) ** offset * value > error


def check_arithmetic():
    matrix_literal = source.split("Matrix[7][7]={", 1)[1].split("};", 1)[0]
    matrix = list(map(int, re.findall(r"-?\d+", matrix_literal)))
    assert matrix == [
        727650 * entry for row in invert(collocation(6, U)) for entry in row
    ]
    exp9 = sum(Q(9**k, factorial(k)) for k in range(121)) + Q(
        9**121, factorial(121)
    ) / (1 - Q(9, 122))
    assert Q(1 + 250 * exp9, 2**640) + Q(9**251, factorial(251)) < Q(1, 2**618)
    assert 2**8 * 17**9 < 2**45
    assert (Q(9, 2**512) + Q(1, 2**573)) * 256**9 + sum(
        Q(256**j, 2**512) for j in range(9)
    ) < Q(1, 2**430)
    assert prod(factorial(j) for j in range(10)) < 2**71
    assert factorial(5) * 5 * Q(2 ** (185 + 71), 2**429) * 2 + Q(
        factorial(5) * 2 ** (230 + 71), 2**612
    ) + Q(5, 2) * (Q(1, 10**82) + Q(1, 2**640)) < Q(1, 2**88)
    assert Q(10, 2**618) + Q(16, 2**640) < Q(1, 2**612)
    assert 13 * 10**82 < numbers[10] < Q(82, 5) * 10**82
    assert 13 * 10**82 < numbers[9] < 17 * 10**82


def root_upper(value):
    denominator = 10**12
    return Q(
        1 + isqrt(value.numerator * denominator**2 // value.denominator), denominator
    )


def charges():
    source = Path(__file__).with_name("endpoints.cpp").read_text()
    names = ("LowCharge", "HighCharge", "TimeCharge")
    matrix = {
        key: list(
            map(
                int,
                re.findall(r"\d+", source.split(key + "[2][6]=", 1)[1].split(";")[0]),
            )
        )
        for key in names
    }
    nodal = Q(92, 100000 * factorial(7))
    for n in (9, 10):
        for k in range(1, n // 2 + 1):
            i = 6 * (n - 9) + k
            moments = root_upper(moment(k, n, 6) * moment(k, n, 8))
            for band, maximum in (
                ("LowCharge", 13),
                ("HighCharge", 17 if n == 9 else Q(82, 5)),
            ):
                factor = nodal * (Q(maximum) / 2) ** 7
                growth = 1 + factor * Q(n - k, n) ** 7
                value = Q(211, 100) * factor * moments * growth ** (n - 3)
                assert value < Q(matrix[band][i], 10**6)
            sixth, eighth = (
                max(trace_moment(n, k, j, d) for j in range(1, n // 2 + 1))
                for d in (6, 8)
            )
            assert nodal * 4**7 * root_upper(sixth * eighth) < Q(
                matrix["TimeCharge"][i], 10**6
            )
    assert Q(2 * (2 * 47**9 + sum(47**j for j in range(9)) + 128), 2**88) < Q(1, 10**9)


if __name__ == "__main__":
    interpolation_bounds()
    check_roots()
    check_arithmetic()
    charges()
    print("The endpoint rational bounds passed.")
