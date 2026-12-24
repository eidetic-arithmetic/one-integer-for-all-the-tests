"""Construct extremal games, then solve every deletion by backward induction."""
from functools import cache
from itertools import combinations, permutations
from math import perm


def game(n, d, q):
    vertices = set(range(n))
    tasks = []
    for prefix in permutations(range(n), d-2):
        rest = sorted(vertices.difference(prefix))
        cover = set()
        if q == 2:
            cover.update(zip(rest[::2], rest[1::2]))
            if len(rest) % 2:
                cover.add(tuple(rest[-2:]))
        for edge in combinations(rest, 2):
            for zero in ([edge] if edge in cover else [(x,) for x in edge]):
                tasks.append((prefix, edge, zero))

    def report(task, history, page):
        prefix, edge, zero = tasks[task]
        used = tuple(i for i, _ in history)
        remaining = sorted(vertices.difference(used, [page]))
        if any(r for _, r in history):
            # After an early mismatch choose a safe completion by one more bit.
            options = list(combinations(remaining, d-len(used)-1))
            return int(set(used + (page,) + options[0]) == set(prefix + edge))
        if len(used) < d-2:
            return int(page != prefix[len(used)])
        if page in zero or page not in edge:
            return 0
        other = next(x for x in edge if x != page)
        return 1 + remaining.index(other) % (q-1)

    @cache
    def win(history, live):
        used = {i for i, _ in history}
        for page in vertices-used:
            if len(used) == d-1:
                if all(used | {page} != set(tasks[t][0]+tasks[t][1]) for t in live):
                    return True
            else:
                groups = {}
                for t in live:
                    groups.setdefault(report(t, history, page), []).append(t)
                if all(win(history+((page, r),), tuple(g)) for r, g in groups.items()):
                    return True
        return False

    ids = tuple(range(len(tasks)))
    s = n-d+2
    assert len(ids) == perm(n, d) - (q == 2)*perm(n, d-2)*((s+1)//2)
    assert not win((), ids)
    for x in ids:
        assert win((), ids[:x]+ids[x+1:])
    print(n, d, q, len(ids))
    win.cache_clear()


def private_lines():
    """All subsets of the four-bit cube. Hole sets must dominate."""
    best = 0
    for mask in range(1 << 16):
        if mask.bit_count() <= best:
            continue
        if all(not (mask >> v & 1) or
               any(not (mask >> (v ^ (1 << i)) & 1) for i in range(4))
               for v in range(16)):
            best = mask.bit_count()
    assert best == 12
    print("Private words per four-set:", best)


if __name__ == "__main__":
    for n, d in [(4, 3), (5, 3), (5, 4), (6, 4)]:
        for q in (2, 3):
            game(n, d, q)
    private_lines()
