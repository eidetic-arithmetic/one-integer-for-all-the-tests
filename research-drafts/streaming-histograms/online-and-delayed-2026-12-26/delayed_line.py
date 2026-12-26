"""Interval recurrence for exact delayed sums, with independent finite checks.

Run leancap-run python3 -B delayed_line.py next to delayed_records.py.
The solver keeps all undominated contributions to unfinished ancestor charges.
"""

from functools import cache
from itertools import combinations
from math import gcd

from delayed_records import minimum_width


@cache
def partitions(total, slots, largest):
    """Unordered positive interval lengths, descending, no padding."""
    if total == 0:
        return ((),)
    if slots == 0 or slots * largest < total:
        return ()
    result = []
    for first in range(min(largest, total), (total - 1) // slots, -1):
        result.extend((first, *tail) for tail in partitions(total - first, slots - 1, first))
    return tuple(result)


def insert(frontier, candidate):
    """Retain componentwise minimal tuples."""
    def leq(a, b):
        return all(x <= y for x, y in zip(a, b, strict=True))

    if any(leq(old, candidate) for old in frontier):
        return
    frontier[:] = [old for old in frontier if not leq(candidate, old)]
    frontier.append(candidate)


def step(span, alphabet, delay, cap, previous):
    answer = {}
    # Profiles include the current charge at the last position. It has
    # already been tested on each child and is discarded in this sum.
    for size in range(1, cap - delay * span + 1):
        frontier = []
        for lengths in partitions(size + span, alphabet, cap - delay * span):
            if any(x not in previous for x in lengths):
                continue
            partials = [(0,) * (delay - 1)]
            for x in lengths:
                following = []
                for base in partials:
                    for child in previous[x]:
                        charge = tuple(a + b for a, b in zip(base, child[:-1], strict=True))
                        if not charge or charge[-1] <= cap:
                            insert(following, charge)
                partials = following
                if not partials:
                    break
            for charge in partials:
                insert(frontier, (size + span, *charge))
        if frontier:
            answer[size] = tuple(sorted(frontier))
    return answer


def first_failure(span, alphabet, delay, cap):
    """First impossible horizon, or None if every horizon is feasible."""
    if min(span, delay, cap) < 1 or alphabet < 1:
        raise ValueError("Positive span, alphabet, delay and cap required.")
    if cap <= delay * span:
        return (cap - 1) // span + 1
    profiles = {
        size: (tuple(size + h * span for h in range(1, delay + 1)),)
        for size in range(1, cap - delay * span + 1)
    }
    seen = set()
    horizon = delay
    while 1 in profiles:
        key = tuple(profiles.items())
        if key in seen:
            return None
        seen.add(key)
        profiles = step(span, alphabet, delay, cap, profiles)
        horizon += 1
    return horizon


def check_optima():
    """Find upper and lower certificates separately by profile iteration."""
    tested = []
    for span in range(1, 5):
        for alphabet in (2, 3, 5):
            max_delay = 9 if alphabet == 2 else (5 if alphabet == 3 else 3)
            for delay in range(1, max_delay + 1):
                cap = (span + (span + alphabet - 2) // (alphabet - 1)
                       if delay == 1 else 4 * span * (delay - 1))
                assert first_failure(span, alphabet, delay, cap) is None
                obstruction = first_failure(span, alphabet, delay, cap - 1)
                assert obstruction is not None
                tested.append((span, alphabet, delay, cap, obstruction))
    print(f"Interval optima: {len(tested)} exact infinite values, "
          f"largest finite obstruction N={max(item[-1] for item in tested)}")
    print("Binary increments, two labels (delay, threshold, failure one below):",
          [item[2:] for item in tested if item[:2] == (1, 2)])


def finite_comparisons():
    checks = 0
    for horizon in range(1, 7):
        for alphabet in (2, 3):
            for delay in range(1, horizon + 2):
                exact, _ = minimum_width(2, alphabet, horizon, delay)
                failure = first_failure(1, alphabet, delay, exact)
                lower = first_failure(1, alphabet, delay, exact - 1)
                assert failure is None or failure > horizon
                assert lower is not None and lower <= horizon
                checks += 1
    print(f"Independent interval and two-mark tree comparisons: {checks}")


def residue_gain():
    checks = 0
    for diameter in range(1, 8):
        for count in range(diameter):
            for inside in combinations(range(1, diameter), count):
                digits = (0, *inside, diameter)
                if gcd(*digits) != 1:
                    continue
                for mask in range(1, 1 << 10):
                    expanded = 0
                    for digit in digits:
                        expanded |= mask << digit
                    gain = expanded.bit_count() - mask.bit_count()
                    assert gain >= 1
                    assert diameter * gain >= min(diameter**2, mask.bit_count())
                    checks += 1
    print(f"Residue growth: {checks} nonempty set and primitive alphabet pairs")


if __name__ == "__main__":
    check_optima()
    finite_comparisons()
    residue_gain()
