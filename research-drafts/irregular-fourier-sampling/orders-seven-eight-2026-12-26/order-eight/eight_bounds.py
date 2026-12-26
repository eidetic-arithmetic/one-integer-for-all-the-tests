"""Check the tables, rational root bracket and analytic bounds for order eight."""

from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement
from math import comb, factorial, lcm, prod
import re
from pathlib import Path
from sys import path

path.insert(0, str(Path(__file__).resolve().parent.parent))
from seven_bounds import add, bernstein, evaluate, interpolation_bounds, multiply, scale
from seven_subdivisions import collocation, invert
from mixed_budget import max_moment
from orbital_moments import maximum

SHAPE_NODES = tuple(Q(j, 24) for j in (0, 1, 8, 16, 23, 24))
SHAPE_PRODUCT = Q(194, 100000)
SHAPE_NORM = Q(321, 100)
APERTURE_NORM = Q(211, 100)
END = 13975864001001039918030666771288371057013541243006190367039651496516804019023397299419
SCALE = 1 << 50
TRUNCATION = 5


def up(n):
    n *= SCALE
    return -(-n.numerator // n.denominator)


def shape_interpolation():
    largest_norm = Q(0)
    largest_ratio = Q(0)
    for k in range(96):
        x = [Q(k, 96), Q(1, 96)]
        cardinal = []
        nodal = [Q(1)]
        for t in SHAPE_NODES:
            nodal = multiply(nodal, add(x, [-t]))
            polynomial = [Q(1)]
            for s in SHAPE_NODES:
                if s != t:
                    polynomial = multiply(polynomial, scale(add(x, [-s]), 1 / (t - s)))
            cardinal.append(polynomial)
        signed_sum = [Q(0)]
        for p in cardinal:
            signed_sum = add(
                signed_sum, scale(p, 1 if evaluate(p, Q(1, 2)) > 0 else -1)
            )
        largest_norm = max(largest_norm, *bernstein(6, signed_sum))
        b = [1]
        xp = one_minus_xp = [Q(1)]
        for _ in range(5):
            xp = multiply(xp, x)
            one_minus_xp = multiply(one_minus_xp, add([1], scale(x, -1)))
        b = add(add(b, scale(xp, -1)), scale(one_minus_xp, -1))
        for p, q in zip(bernstein(6, nodal), bernstein(6, b), strict=True):
            assert q >= 0
            if q:
                largest_ratio = max(largest_ratio, abs(p) / q)
            else:
                assert p == 0
    assert largest_norm < SHAPE_NORM
    assert largest_ratio < SHAPE_PRODUCT


@cache
def tail_norm(k):
    assert 1 <= k <= 6
    return sum(
        comb(last - 1, k - 1) * SHAPE_NORM ** (6 - last) for last in range(k, 7)
    ) / comb(6, k)


def mixed_multiplier(a, b):
    if a + b < TRUNCATION:
        return 1
    if a and b:
        return (tail_norm(a) + tail_norm(b)) / 2
    return tail_norm(a + b) * (1 + SHAPE_NORM**6) / 2


def mixed_coefficient(a, b, q):
    if not a + b or a + b > TRUNCATION:
        return Q(0)
    derivative = sum(
        comb(6 * a, j)
        * comb(6 * b, j)
        * factorial(j)
        * q ** (6 * (a + b) - j)
        * max_moment(8, 6 * (a + b) - j)
        for j in range(6 * min(a, b) + 1)
    )
    residue = (SHAPE_PRODUCT / (2**6 * factorial(6))) ** (a + b)
    return derivative * residue * mixed_multiplier(a, b)


def shape_factors():
    grid = (0, 1, 8, 16, 23, 24, 25, 32, 40, 47, 48)
    for free in combinations_with_replacement(grid, 6):
        a = (0, *free, 48)
        diffs = [a[j] - a[i] for j in range(8) for i in range(j)]
        repeats = diffs.count(0)
        assert 48 ** (28 - repeats) * 15**repeats < 2**103 * prod(d for d in diffs if d)


def bracket():
    assert str(END) in Path(__file__).with_name("eight-nodes.cpp").read_text()
    for offset in (0, 1):
        z = Q(END + offset, 2 * 10**84)
        sine = sum(
            (-1) ** k * z ** (2 * k + 1) / factorial(2 * k + 1) for k in range(101)
        )
        cosine = sum((-1) ** k * z ** (2 * k) / factorial(2 * k) for k in range(101))
        sine_coefficient = 15 - 6 * z * z
        cosine_coefficient = z**3 - 15 * z
        value = sine_coefficient * sine + cosine_coefficient * cosine
        error = abs(sine_coefficient) * z**203 / factorial(203) + abs(
            cosine_coefficient
        ) * z**202 / factorial(202)
        assert (-1) ** offset * value > error


def matrix_literal(m):
    D = lcm(*(a.denominator for row in m for a in row))
    return (
        "{"
        + ", ".join("{" + ", ".join(str(int(D * a)) for a in row) + "}" for row in m)
        + "}",
        D,
    )


def aperture_matrix():
    interpolation_bounds()
    nodes = [Q(j, 16) for j in (0, 1, 4, 8, 12, 15, 16)]
    expected = invert(collocation(6, nodes))
    source = Path(__file__).with_name("eight-certificate.cpp").read_text()
    block = source.split("ApertureMatrix[7][7] = {")[1].split("};")[0]
    assert list(map(int, re.findall(r"-?\d+", block))) == [
        727650 * t for row in expected for t in row
    ]
    bound = Q(95 * 28**12 + sum(28**j for j in range(12)), 2**94)
    assert bound < Q(12, 10**10)


def check_certificate_data():
    shape_interpolation()
    aperture_matrix()
    shape_factors()
    bracket()
    source = Path(__file__).with_name("eight_certificate.inc").read_text()
    B = invert(collocation(5, SHAPE_NODES))
    assert max(sum(abs(a) for a in row) for row in B) < 28
    matrix, denominator = matrix_literal(B)
    assert f"constexpr int ShapeDenominator={denominator};" in source
    assert f"constexpr int ShapeMatrix[6][6]={matrix};" in source
    sixth, _ = maximum(8, 6)
    eighth, _ = maximum(8, 8)
    seventh = Q(26, 10000)
    assert sixth == Q(244, 63063) and eighth == Q(47, 27027)
    assert seventh**2 > sixth * eighth
    aperture = Q(92, 100000) * 5**7 / factorial(7) * seventh
    assert f"constexpr int64_t ApertureCharge={up(aperture)};" in source
    exact = []
    coefficients = {
        (a, b): APERTURE_NORM * mixed_coefficient(a, b, Q(14))
        for a in range(6)
        for b in range(6 - a)
        if a + b
    }
    for sx in range(7):
        for sy in range(7):
            exact.append(
                up(
                    sum(
                        comb(sx, a) * comb(sy, b) * c
                        for (a, b), c in coefficients.items()
                        if a <= sx and b <= sy
                    )
                )
            )
    label_literal = source.split("LabelCharge[7][7]=")[1].split(";")[0]
    assert list(map(int, re.findall(r"-?\d+", label_literal))) == exact
    assert max(exact) < SCALE * Q(3788, 10**6)
    assert exact[1] < SCALE * Q(122, 10**6)
    assert aperture < Q(38, 10**6)
    assert (
        7
        * sum(
            comb(11 - u, 5) * comb(5 + u, 5) * comb(11 - w, 5) * comb(5 + w, 5)
            for w in range(4)
            for u in range(w + 1)
        )
        == 278218276
    )
    assert 125411328000 * 2**51 < 9**28
    assert 2 + sum(5 ** (j + 1) * 5 * 6**j for j in range(7)) < 2**35
    assert 2 * (Q(1, 10**84) + Q(1, 2**640)) + Q(
        2**217 + 2**16 * (2**208 + 2**157), 2**320
    ) < Q(1, 2**95)
    normals = source.split("Normals[10][2]=")[1].split(";")[0]
    nums = list(map(int, re.findall(r"-?\d+", normals)))
    assert len(nums) == 20
    assert all(
        0 < a * a + b * b < 2**50 for a, b in zip(nums[::2], nums[1::2], strict=True)
    )


if __name__ == "__main__":
    check_certificate_data()
    print(
        "Integer inverse matrix, mixed interpolation budget, shape factors and root checked."
    )
    for upper in [Q(14)]:
        total = APERTURE_NORM * sum(
            comb(6, a) * comb(6, b) * mixed_coefficient(a, b, upper)
            for a in range(6)
            for b in range(6 - a)
        )
        print(upper, "largest shape error", float(total))
