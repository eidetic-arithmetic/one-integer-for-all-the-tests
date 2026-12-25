"""One hidden bit for two ordinary and two infrequent symbols.

Each block has b data slots and a tag. The tag slot carries no data.
In an ordinary block keep the two counts. In a block with an infrequent
symbol keep just the first such symbol. No probability is needed to
encode, read or reconstruct. Estimates here use exact rational arithmetic.
"""

from fractions import Fraction as Q

from batches import complete


def send(flag, previous, cell):
    """Read one data slot. Return (bit, new flag). The previous bit is public."""
    if flag:
        return previous, 1
    return cell % 2, cell // 2


def read(bits, tag):
    """Return counts of retained ordinary (0,1) and first rare (2,3) symbols."""
    if tag:
        return 0, 0, 1-bits[-1], bits[-1]
    ones = sum(bits)
    return len(bits)-ones, ones, 0, 0


def cdf(blocks, width, occupied, k):
    """Conditional probability that the reconstructed rare count is <= k."""
    m, b, h = blocks, width, occupied
    if k < h:
        return Q(0)
    if k >= b*h:
        return Q(1)
    # Invert the mean number of occupied blocks at the upper rounding cut.
    cut = m * (1 - (1 - Q(2*k+1, 2*m*b))**b)
    return max(Q(0), min(Q(1), cut - h + Q(1, 2)))


def draw(blocks, width, occupied, rng):
    """One uniform point, shared by all the bisection comparisons."""
    m, b, h = blocks, width, occupied
    if not (0 <= h <= m and b > 0):
        raise ValueError("invalid block or occupancy count")
    lo, hi = h, b*h
    if lo == hi:
        return lo
    # Every possible cut has denominator dividing this integer.
    n = (2*m*b)**b
    u = Q(rng.randrange(n), n)
    while lo < hi:
        mid = (lo+hi)//2
        if u < cdf(m, b, h, mid):
            hi = mid
        else:
            lo = mid+1
    return lo


def restore(width, counts, rng):
    """Randomize the missing data. Pass e.g. an instance of random.Random."""
    if width < 1 or len(counts) != 4 or min(counts) < 0:
        raise ValueError("need a positive width and four nonnegative counts")
    a, r = counts[:2], counts[2:]
    empty, rem = divmod(sum(a), width)
    if rem:
        raise ValueError("incomplete ordinary block")
    h = sum(r)
    k = draw(empty+h, width, h, rng)
    return complete(a, width*h-k, rng) + complete(r, k-h, rng)
