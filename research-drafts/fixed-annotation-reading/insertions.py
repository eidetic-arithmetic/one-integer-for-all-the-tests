"""Test whether every insertion can be identified by the unique legal deletion.

Only the first two difficult cases, four readings with three symbols and
five with four, are enumerated here. See adaptive.md for the Ramsey argument.
"""
from itertools import permutations, product
from math import factorial


def insert(word, i, a):
    return word[:i]+(a,)+word[i:]


def delete(word, j):
    return word[:j]+word[j+1:]


def lines(parents, q):
    """One basket per parent and insertion position. Any one child suffices."""
    size = len(parents[0])+1
    for w in parents:
        for i in range(size):
            candidates = (insert(w, i, a) for a in range(q))
            yield tuple(u for u in candidates
                        if all(delete(u, j) not in parents for j in range(size) if j != i))


def extend_twice(baskets, q):
    """Pick one word per basket so each can itself extend in every position."""
    universe = {u for row in baskets for u in row}
    size = len(baskets[0][0])+1

    def obstacles(w, i):
        # A further child formed with a must have no second legal deletion.
        for a in range(q):
            v = insert(w, i, a)
            bad = {delete(v, j) for j in range(size) if j != i} & universe
            if w not in bad:
                yield bad

    need = {w: [tuple(obstacles(w, i)) for i in range(size)] for w in universe}

    def possible(w, chosen):
        return all(any(not bad & chosen for bad in opts) for opts in need[w])

    def search(chosen, open_baskets):
        if not open_baskets:
            return tuple(sorted(chosen))
        reduced = []
        for row in open_baskets:
            good = [w for w in row if possible(w, chosen)
                    and all(possible(v, chosen | {w}) for v in chosen)]
            if not good:
                return None
            reduced.append(good)
        j = min(range(len(reduced)), key=lambda i: len(reduced[i]))
        for w in reduced[j]:
            out = search(chosen | {w}, reduced[:j]+reduced[j+1:])
            if out:
                return out
        return None

    return search(set(), baskets)


def obstruction(q):
    # By relabeling, F1={0}, and the insertions around 0 are 01,10 or 01,20.
    count = viable = 0
    for second in (((0, 1), (1, 0)), ((0, 1), (2, 0))):
        for third in product(*lines(second, q)):
            count += 1
            assert len(set(third)) == factorial(3)
            fourth = tuple(lines(third, q))
            if not all(fourth):
                continue
            viable += 1
            if q == 3 or extend_twice(fourth, q) is not None:
                raise AssertionError("found a full family")
    print(q, "symbols:", count, "third levels,", viable, "extend through four,",
          "none through", q+1)
    return count, viable


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    # Positive control. All permutations of r symbols in insertion order
    # admit a child by inserting a fresh symbol in any gap.
    for r in range(2, 5):
        initial = tuple(permutations(range(r)))
        next_level = extend_twice(tuple(lines(initial, r+2)), r+2)
        assert len(next_level) == factorial(r+1) and all(lines(next_level, r+2))
    assert obstruction(3) == (5, 0)
    assert obstruction(4) == (208, 180)
