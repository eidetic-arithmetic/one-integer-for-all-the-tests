"""Rational margins in two-anchors.md. No floating point or third-party packages."""
from fractions import Fraction as Q
from math import factorial

from check_two_free import minus_log


def atan_bound(x):
    assert 0 <= x < 1
    high = sum((-1)**j * x**(2*j+1)/(2*j+1) for j in range(11))
    return high - x**23 / 23, high


def check():
    k, t = Q(".24"), Q("1.1")
    assert 4*k/(1-k*k) > Q("1.01")
    c, r = (1+k*k)/(1-k*k), 2*k/(1-k*k)
    assert 3*r*r < 1 and 3*k < 1
    # atan k, sin t, cos t and their Taylor bounds
    sin_hi = sum((-1)**j*t**(2*j+1)/factorial(2*j+1) for j in range(7))
    sin_lo = sin_hi - t**15/factorial(15)
    cos_lo = sum((-1)**j*t**(2*j)/factorial(2*j) for j in range(8))
    cos_hi = cos_lo + t**16/factorial(16)
    pi_lo, pi_hi = Q("3.14159"), Q("3.14160")
    value_hi = (pi_hi/2 - t + atan_bound(r)[1] + 4*atan_bound(r*sin_hi)[1]
                + 2*atan_bound(k*sin_hi/(1+k*cos_lo))[1])
    slope_lo = (-1 + 4*r*cos_lo/(1+r*r*sin_hi**2)
                + 2*k*(cos_lo+k)/(1+2*k*cos_hi+k*k))
    slope_hi = (-1 + 4*r*cos_hi/(1+r*r*sin_lo**2)
                + 2*k*(cos_hi+k)/(1+2*k*cos_lo+k*k))
    assert value_hi < Q("3.029")
    assert Q(".026") < slope_lo < slope_hi < Q(".029")
    assert value_hi + (pi_hi-t)*slope_hi < pi_lo
    assert 1/(1-k*k) - 1/(2*k) + 1 < 0
    logk = minus_log(k)[0]
    assert logk-c > Q(".29")
    assert (minus_log((1-k)/(1+k))[0]+logk)/2 - c/(1+k) > Q(".04")
    print("Angle, tangent, and connecting segment margins verified exactly.")


if __name__ == "__main__":
    check()
