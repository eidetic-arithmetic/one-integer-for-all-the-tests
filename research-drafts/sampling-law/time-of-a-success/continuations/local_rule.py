"""Decode a very large binomial grid using integer arithmetic and local walks.

Input: total data trials n, successes y, positive step d, last level L.
Use fractions.Fraction for d. No table of size n or L is constructed.
"""

from fractions import Fraction as Q


def _log_unit(a, budget):
    """Approximate log(a), 1 <= a <= 2, with error at most 1/budget."""
    t = (a - 1) / (a + 1)
    total, power, odd = Q(0), t, 1
    while 3 * budget * power > 1:
        total += 2 * power / odd
        power *= t * t
        odd += 2
    return total


def log_ratio(a, budget):
    """Signed rational approximation with absolute error <= 1/budget."""
    a = Q(a)
    if a <= 0 or budget <= 0:
        raise ValueError("positive argument and error denominator required")
    if a < 1:
        return -log_ratio(1 / a, budget)
    e = a.numerator.bit_length() - a.denominator.bit_length()
    if a < 1 << e:
        e -= 1
    result = _log_unit(a / (1 << e), 2 * budget)
    if e:
        result += e * _log_unit(Q(2), 2 * e * budget)
    return result


def edge(z, j, h):
    """Integer weight with denominator h^2, approximating exp(-j*z/8)."""
    den = h * h
    x = j * z / 8
    if 1 + x >= den:
        return 1
    a = 1 + x / h
    return 1 + (den * a.denominator**h - 1) // a.numerator**h


def walks(z, h, start, stop, steps):
    """Successive integer row sums restricted to [start,stop], inclusive."""
    low, high = max(start - steps, 0), stop + steps
    edges = {j: edge(z, j, h) for j in range(low, high)}
    layer = {j: 1 for j in range(low, high + 1)}
    for r in range(steps + 1):
        yield tuple(layer[j] for j in range(start, stop + 1))
        if r == steps:
            break
        low, high = max(0, start - steps + r + 1), high - 1
        layer = {
            j: (edges[j - 1] * layer[j - 1] if j else 0)
            + edges[j] * layer[j + 1]
            for j in range(low, high + 1)
        }


def ceiling(z, h):
    """Least integer k with k^h >= the maximum h-step integer row sum."""
    for row in walks(z, h, 0, h, h):
        pass
    target = max(row)
    lo, hi = 0, 2 * h**2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**h < target:
            lo = mid
        else:
            hi = mid
    return hi


def weights(z, h, j, k):
    """Integer vertex weights at j and j+1, in order from the top."""
    u = v = 0
    for a, b in walks(z, h, j, j + 1, h - 1):
        u, v = k * u + a, k * v + b
    return u, v


def depth(n, step, levels):
    """Small, slowly growing depth used only once c >= sqrt(L)."""
    c = n * step / levels
    if c**2 < levels:
        return 1
    size = min(levels, 1 // (step * levels))
    return size.bit_length().bit_length()


def choose(n, y, step, levels, *, weighted=True):
    """One deterministic decision. With weighted=False use an ordinary likelihood."""
    d = Q(step)
    if n < 1 or not 0 <= y <= n or levels < 1 or not 0 < d * levels < 1:
        raise ValueError("invalid grid or count")
    if y == 0:
        return 0
    i = y // (n * d)
    if i >= levels:
        return levels
    if i == 0:
        return 1
    h = depth(n, d, levels) if weighted else 1
    slope, intercept = line(n, d, levels, i, h)
    return i + (y * slope > intercept)


def line(n, d, levels, i, h):
    """Upper wins over lower at y*slope > intercept in an interior gap."""
    z = n * d / levels**2
    u, v = weights(z, h, levels - i - 1, ceiling(z, h))
    # Upper against lower. A tie, including the allowed log tolerance, is harmless.
    size = 4 * levels.bit_length()
    positive = log_ratio(Q(i + 1, i), size * n)
    negative = log_ratio((1 - i * d) / (1 - (i + 1) * d), size * n)
    return positive + negative, n * negative - 2 * log_ratio(Q(u, v), size)
