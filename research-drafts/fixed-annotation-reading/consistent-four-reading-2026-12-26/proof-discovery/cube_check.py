"""A second exact calculation of the maximum last cover for binary pages.

Each line is an edge of the cube. Complements of minimal vertex covers
are maximal independent sets. Enumerate the latter as maximal cliques of
the complement graph. This implementation does not use the line recursion.
"""

from functools import lru_cache
from itertools import combinations


def minimal_covers(faces):
    """Face masks are in lexicographic order of the retained coordinates."""
    n = len(faces)
    vertices = 1 << n
    universe = (1 << vertices) - 1
    compatible = [universe ^ (1 << v) for v in range(vertices)]
    for indices, mask in zip(combinations(range(n), n - 1), faces):
        if not 0 <= mask < (1 << (vertices // 2)):
            raise ValueError("face outside cube")
        free = next(i for i in range(n) if i not in indices)
        for word in range(vertices // 2):
            if (mask >> word) & 1:
                left = sum(((word >> j) & 1) << i for j, i in enumerate(indices))
                right = left | (1 << free)
                compatible[left] &= ~(1 << right)
                compatible[right] &= ~(1 << left)

    def cliques(chosen, candidates, excluded):
        if not candidates:
            if not excluded:
                yield universe ^ chosen
            return
        # Every maximal extension includes the pivot or one of the vertices
        # incompatible with it. Otherwise the pivot itself could be added.
        pivot = (candidates & -candidates).bit_length() - 1
        branch = candidates & ~compatible[pivot]
        while branch:
            bit = branch & -branch
            adjacent = compatible[bit.bit_length() - 1]
            yield from cliques(chosen | bit, candidates & adjacent, excluded & adjacent)
            candidates ^= bit
            excluded |= bit
            branch ^= bit

    return cliques(0, universe, 0)


@lru_cache(None)
def triple_masks(colors):
    pairs = tuple(1 if x == y else 6 for x, y in combinations(colors, 2))
    return tuple(sorted(minimal_covers(pairs)))


@lru_cache(None)
def maximum(faces):
    return max(mask.bit_count() for mask in minimal_covers(faces))


def check_tables():
    """Check both generators on every ordered-by-color type with three parts."""
    from overlap import masks, tables
    from pages import patterns

    count = 0
    for key in patterns(3):
        if masks(key) != triple_masks(key):
            raise ValueError(f"triple masks disagree on {key}")
    for key in patterns(4):
        _, _, table = next(tables(key))
        for faces, result in table.items():
            if maximum(faces) != result:
                raise ValueError(f"four-page scores disagree on {key}, {faces}")
            count += 1
    return count


if __name__ == "__main__":
    print("Agreed on", check_tables(), "labeled rows.")
