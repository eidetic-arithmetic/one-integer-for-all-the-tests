"""Exact integer and rational comparisons for the balanced spectrum paper.

Use Python 3 with python-flint and assertions enabled. The four bivariate
polynomials are the substitutions in the proof of the scalar comparison.
"""
from fractions import Fraction as F
from math import comb

from flint import fmpz_mpoly_ctx


def negative_discriminant(A, B, T, denominator, numerator):
    """Return -27 times the discriminant after clearing the denominator."""
    e = A*A*denominator
    d = 2*e-numerator
    a = B*B*denominator
    b = 2*a-numerator
    c = a+e-T*T*denominator-2*numerator
    i = 12*a*e-3*b*d+c*c
    j = 72*a*c*e+9*b*c*d-27*a*d*d-27*b*b*e-2*c**3
    return j*j-4*i**3


def positive(poly, degree, count):
    coefficients = poly.to_dict()
    assert poly.degrees() == degree and len(coefficients) == count
    assert min(coefficients.values()) > 0 and (0, 0) in coefficients
    assert (0, degree[1]) in coefficients
    print('degrees', degree, 'positive coefficients', len(coefficients))


def large():
    v, u = fmpz_mpoly_ctx.get(('v', 'u')).gens()
    # t = n/r. Multiply all lengths, including the unit, by h*(1+u).
    for row in range(4):
        n, r = (7+24*v, 4+4*v) if row == 0 else (6+v, 1)
        h = 500*n*r**3
        one = h*(1+u)
        nu = 500*n**4*(1+u)
        T = nu+(928*n*n*r*r+517*r**4)*(1+u)
        top = 125*n*(2*n**3-r**3)          # h*(t^3/2-1/4)
        split = 250*n**4-3000*n*n*r*r      # h*(t^3/2-6t)
        q = (h+top*u, h+6*h*u, split+7*h*u, split+top*u)[row]
        a = nu-q
        d = T-a
        if row == 2:
            positive(T*q*(q+one)-2*d**3, (12, 3), 41)
            continue
        A, B = a+one//2, q+one
        numerator = a*q*(q*(2*a+d)-one*d)
        denominator = d*(2*a+d)
        check = negative_discriminant(A, B, T, denominator, numerator)
        degrees, count = {0: ((96, 24), 2425), 1: ((72, 24), 1825),
                          3: ((93, 24), 2350)}[row]
        positive(check, degrees, count)


def elevate(n, i, k):
    """Coefficient k after elevating B_i^n to degree 8."""
    if not (0 <= i <= n and 0 <= k-i <= 8-n):
        return F(0)
    return F(comb(n, i)*comb(8-n, k-i), comb(8, k))


def small():
    rows = [(1, 1, '5.5', '5.8', [125, 141, 200, 142, 130]),
            (2, 1, '6.75', '7', [77, 100, 100, 61, 47]),
            (2, 2, '8', '8.2', [78, 50, 100, 49, 67]),
            (3, 1, '8', '8.2', [94, 100, 47, 21])]
    for p, q, lower, upper, h in rows:
        A, B = p+1, q+1
        a, T0, T1 = p+F(1, 2), F(lower), F(upper)
        nu = a+q
        t = F(next(i for i in range(100000, 200000) if i**3 >= nu*10**15), 100000)
        assert (t-F(1, 100000))**3 < nu <= t**3
        assert nu+F('1.856')*t+F('1.034')/t < T1
        d = T0-a
        D = a*q*q/d-a*q/(T0+a)
        assert 2*d**3 > T0*q*(q+1)
        assert negative_discriminant(A, B, T0, 1, D) > 0
        n = len(h)-1
        bounds = []
        for k in range(9):
            total = F(0)
            for i, hi in enumerate(h):
                # (2AB - D - Jacobi - T1^2 z(1-z)) applied to B_i^n.
                mid = 2*A*B-D+2*i*(n-i)+2*A*(n-i)+2*B*i
                left = (n-i+1)*(i-1+2*A)
                right = (i+1)*(n-i-1+2*B)
                factor = F((i+1)*(n-i+1), (n+1)*(n+2))
                total += hi*(mid*elevate(n, i, k)
                             - left*elevate(n, i-1, k)
                             - right*elevate(n, i+1, k)
                             - T1*T1*factor*elevate(n+2, i+1, k))
            bounds.append(total)
        assert min(bounds) > F(2, 5)
        print('small pair', (p, q), 'minimum', min(bounds))


if __name__ == '__main__':
    large()
    small()
