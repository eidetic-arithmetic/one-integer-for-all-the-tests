"""One schedule of success labels independent of the horizon and deadline.

Give an indexable sequence of rational weights. All public trial and date
numbers start at one. Label 0 is an unselected success. A missing date
(None) is always reported as a failure.
"""

from fractions import Fraction as Q
from math import ceil, isqrt

from last_question import parameters


def starts(w, i):
    return ceil(1 / (i**3 * Q(w[i-1])))


def windows(w, through):
    """Yield date, first trial and last trial of all windows starting by through.

    Only weights through two beyond the last such date are needed.
    """
    i = 1
    while True:
        begin = starts(w, i)
        if begin > through:
            return
        _, scale, _ = parameters(w, i)
        end = i**4 * scale // 1
        yield i, begin, end
        i += 1


def _choose(active, t, labels):
    if not active:
        return ()
    k = len(active)
    return tuple(active[(t+j) % k] for j in range(min(labels-1, k)))


def question(w, trial, labels=2):
    """Return the ordered dates of labels 1,2,... for the given trial."""
    if trial < 1 or labels < 2:
        raise ValueError("use positive trial numbers and at least two labels")
    root = isqrt(trial)
    if root**2 == trial:
        return ((root & -root).bit_length(),)
    return _choose([i for i, _, end in windows(w, trial) if end >= trial], trial, labels)


def reply(dates, success):
    if success is None:
        return None
    return dates.index(success)+1 if success in dates else 0


def _hits(lo, hi, period, residue):
    """Integers t in [lo,hi] with t = residue modulo period."""
    return (hi-residue)//period - (lo-1-residue)//period


def exposures(w, lo, hi, targets, labels=2):
    """Exact trial counts grouped by the subset of targets queried.

    Compute without expanding the interval. Periods are bounded by the
    number of overlapping windows. An empty group means none of the
    targets, irrespective of what was asked about other dates.
    """
    if not 1 <= lo <= hi or labels < 2:
        raise ValueError("use 1 <= lo <= hi and at least two labels")
    targets = frozenset(targets)
    if any(i < 1 for i in targets):
        raise ValueError("dates start at one")
    out = {}

    def add(subset, amount):
        if amount:
            key = tuple(sorted(subset))
            out[key] = out.get(key, 0)+amount

    # Replace square trials by the maintenance question.
    first, last = isqrt(lo-1)+1, isqrt(hi)
    squares = last-first+1
    for i in targets:
        if i > last.bit_length():
            continue
        counted = _hits(first, last, 1 << i, 1 << (i-1))
        add((i,), counted)
        squares -= counted
    add((), squares)

    spans = [(i, max(lo, a), min(hi, b)+1) for i, a, b in windows(w, hi) if b >= lo]
    boundaries = sorted({lo, hi+1} | {j for _, a, b in spans for j in (a, b)})
    for a, b in zip(boundaries, boundaries[1:]):
        active = [i for i, start, stop in spans if start <= a < stop]
        period = max(1, len(active))
        start, end = isqrt(a-1)+1, isqrt(b-1)
        square_counts = [0]*period
        for r in range(period):
            square_counts[r*r % period] += _hits(start, end, period, r)
        for r in range(period):
            amount = _hits(a, b-1, period, r)-square_counts[r]
            add(targets.intersection(_choose(active, r, labels)), amount)
    assert min(out.values()) > 0 and sum(out.values()) == hi-lo+1
    return out


def pack(counts):
    """Private-memory variant. A self-delimiting word for each nonnegative count."""
    bits = []
    for y in counts:
        if not isinstance(y, int) or y < 0:
            raise ValueError("supply nonnegative integers")
        word = bin(y+1)[2:]
        bits += [0]*(len(word)-1)
        bits.extend(int(b) for b in word)
    return tuple(bits)


def unpack(bits, size):
    """Read size counts from a possibly padded stream. None if incomplete."""
    it = iter(bits)
    ans = []
    try:
        for _ in range(size):
            k = 0
            while next(it) == 0:
                k += 1
            x = 1
            for _ in range(k):
                x = x*2+next(it)
            ans.append(x-1)
    except StopIteration:
        return None
    return tuple(ans)
