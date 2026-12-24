"""Sharp errors and least-cost fixed lists for reading a decreasing path.

A cut of length k has k unit edges then zeros. Cuts start at length 1.
Site 0 is given. The terminal site N is an unpaid zero, possibly at
infinity. All computations here are numerical (binary64).
"""

from math import asin, ceil, inf, isfinite, pi, sin, sqrt


def gap(left, right):
    """Half the difference in cut norms. Stable for consecutive large cuts."""
    if not 1 <= left <= right:
        raise ValueError("cut lengths must satisfy 1 <= left <= right")
    if left == right:
        return 0.
    a, b = pi / (2 * (left + 2)), pi / (2 * (right + 2))
    delta = a if right == inf else a * ((right - left) / (right + 2))
    return 2 * sin(a + b) * sin(delta)


def error(sites, terminal=inf):
    """Sharp worst absolute error. Supply paid sites only, in increasing order."""
    sites = (0, *sites, terminal)
    return max(gap(i + 1, j) for i, j in zip(sites, sites[1:]))


def backward(tolerance, terminal=inf):
    """Yield the least possible last paid index and continue toward the origin."""
    if not 0 < tolerance or not isfinite(tolerance):
        raise ValueError("use finite positive tolerance")
    if terminal != inf and (not isinstance(terminal, int) or terminal < 1):
        raise ValueError("terminal must be a positive integer or infinity")
    j = terminal
    while gap(1, j) > tolerance:
        # Invert 1 - cos(pi/(k+2)), then compare both sides of the boundary.
        h = gap(j, inf) + tolerance
        k = max(2, min(j, ceil(pi / (2 * asin(sqrt(h / 2))) - 2)))
        while k > 1 and gap(k - 1, j) <= tolerance:
            k -= 1
        while k < j and gap(k, j) > tolerance:
            k += 1
        j = k - 1
        yield j


def least_sites(tolerance, terminal=inf):
    """Minimize the sum of any nonnegative nondecreasing index prices."""
    return tuple(reversed(list(backward(tolerance, terminal))))


def optimum(budget, terminal=inf, price=lambda j: 1, steps=48):
    """Bisect the least error within a budget, returning (lower, upper, sites).

    price(j) should be nondecreasing and at least one. The comparison uses
    floating-point gaps. The interval is not a directed-rounding certificate.
    """
    if budget < 0 or not isfinite(budget) or steps < 1:
        raise ValueError("use a finite nonnegative budget and positive steps")

    def within(tolerance):
        remaining = budget
        for j in backward(tolerance, terminal):
            remaining -= price(j)
            if remaining < 0:
                return False
        return True

    hi = gap(1, terminal)
    if hi == 0:
        return 0., 0., ()
    if terminal < inf and budget >= terminal - 1:
        if sum(price(j) for j in range(1, terminal)) <= budget:
            return 0., 0., tuple(range(1, terminal))
    while within(hi / 2):
        hi /= 2
    lo = hi / 2
    for _ in range(steps):
        middle = (lo + hi) / 2
        if within(middle):
            hi = middle
        else:
            lo = middle
    return lo, hi, least_sites(hi, terminal)
