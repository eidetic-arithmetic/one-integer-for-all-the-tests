"""Look for the first vanishing Fourier determinant at a clustered grid."""

from itertools import combinations
from math import factorial

from mpmath import mp


def endpoint(n, p, q, width):
    """Centered orbital integral for projections of ranks p,q <= n/2.

    For p >= q the q nonzero overlap eigenvalues have density proportional
    to Vandermonde squared times the Jacobi weight x^(p-q)(1-x)^(n-p-q).
    Integrate the determinant of the two power bases term by term.
    """
    assert 1 <= q <= p <= n // 2

    def moment(j, z):
        a, b = p - q + j + 1, n - p - q + 1
        return mp.beta(a, b) * mp.hyp1f1(a, a + b, z)

    def integral(z):
        row = [moment(j, z) for j in range(2 * q - 1)]
        return mp.det(mp.matrix([[row[i + j] for i in range(q)] for j in range(q)]))

    return integral(mp.j * width) / integral(0) * mp.exp(-mp.j * width * p * q / n)


def distinct(delta, width):
    times = [0, delta, 2 * delta, 1]
    frequencies = [0, delta, 1 - delta, 1]
    z = mp.j * width

    def vandermonde(x):
        return mp.fprod(v - u for u, v in combinations(x, 2))

    mat = mp.matrix(
        [
            [mp.exp(z * (x - mp.fsum(times) / 4) * (y - mp.mpf("0.5"))) for x in times]
            for y in frequencies
        ]
    )
    answer = (
        mp.det(mat)
        * mp.fprod(factorial(i) for i in range(4))
        / (z**6 * vandermonde(times) * vandermonde(frequencies))
    )
    assert abs(answer.imag) < mp.mpf("1e-50")
    return answer.real


def check():
    critical = 2 * mp.findroot(lambda x: mp.sin(x) - x * mp.cos(x), (4, 5))
    print("candidate", mp.nstr(critical, 24))
    for width in (8, critical, 9):
        t = width / mp.mpf(2)
        limit = 3 * (mp.sin(t) - t * mp.cos(t)) / t**3
        assert abs(endpoint(4, 2, 1, width) - limit) < mp.mpf("1e-50")
    for n in range(3, 16):
        cases = [
            (abs(endpoint(n, p, q, critical)), p, q)
            for p in range(1, n // 2 + 1)
            for q in range(1, p + 1)
        ]
        value, p, q = min(cases)
        print(n, len(cases), p, q, mp.nstr(value, 12))
        if n != 4:
            assert value > mp.mpf("0.06")
    for power in (2, 3, 4, 6, 8, 10):
        delta = mp.mpf(10) ** -power
        left, right = critical, critical + 40 * delta
        assert distinct(delta, left) > 0 > distinct(delta, right)
        for _ in range(70):
            middle = (left + right) / 2
            if distinct(delta, middle) > 0:
                left = middle
            else:
                right = middle
        print("gap", power, mp.nstr(left - critical, 14), mp.nstr(right - left, 5))


if __name__ == "__main__":
    mp.dps = 130
    check()
