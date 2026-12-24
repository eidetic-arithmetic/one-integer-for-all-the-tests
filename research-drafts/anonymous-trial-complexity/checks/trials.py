"""Regression tests for anonymous-trials.tex. Independent of the volume replay."""
from collections import defaultdict
from itertools import combinations, product
from random import Random

from anonymous import actions, requirements, succeeds


def tags(n, r):
    count = n if r == 2 else n*n//4
    h = 0
    while r**h < count:
        h += 1
    return product(range(r), repeat=h)


def groups_for(word, r, flips):
    """Labels 0,...,r-1 with -1 absent. Positions 0,...,r-1 are representatives."""
    assert word[:r] == tuple(range(r))
    groups = [tuple(range(r))]
    moving = set()
    for block in flips:
        assert not moving.intersection(block) and min(block) >= r
        moving.update(block)
        a, b = ([i for i in block if word[i] == j] for j in range(2))
        assert a and b and len(a)+len(b) == len(block)
        # Double star of a complete bipartite graph.
        edges = [(x, b[0]) for x in a] + [(a[0], x) for x in b[1:]]
        groups += [edge + tuple(range(2, r)) for edge in edges]
    for i in range(r, len(word)):
        if word[i] >= 0 and i not in moving:
            groups.append((i,) + tuple(j for j in range(r) if j != word[i]))
    assert len(groups) == 1+len(word)-word.count(-1)-r-len(flips)
    return groups


def rows_for(n, r, groups):
    labels = list(tags(n, r))
    assert len(labels) >= len(groups)
    rows = [(x,) + t for group, t in zip(groups, labels) for x in group]
    assert len(set(rows)) == len(rows)
    return rows


def reverse(word, blocks):
    variant = list(word)
    for block in blocks:
        for i in block:
            variant[i] = 1-variant[i]
    return tuple(variant)


def check_disjunctions():
    rng = Random(24012)
    singles = several = boxes = 0
    for r, word, blocks in (
            (2, (0,1,0,1), ((2,3),)),
            (2, (0,1,0,0,1,1), ((2,3,4,5),)),
            (2, (0,1,0,1,1,0,-1), ((2,3),(4,5))),
            (3, (0,1,2,0,1,2), ((3,4),)),
            (3, (0,1,2,0,1,1,0), ((3,4),(5,6))),
            (4, (0,1,2,3,1,0), ((4,5),))):
        n = len(word)
        entries = actions(n, r)
        req = {a: requirements(a) for a in entries}
        for choices in product((-1,0,1), repeat=len(blocks)):
            fixed = reverse(word, [b for b, x in zip(blocks, choices) if x == 1])
            free = [b for b, x in zip(blocks, choices) if x == -1]
            variants = [reverse(fixed, [b for b, x in zip(free, val) if x])
                        for val in product((0,1), repeat=len(free))]
            expected = {requirements(v) for v in variants}
            assert len(expected) == 2**len(free)
            groups = groups_for(fixed, r, free)
            rows = rows_for(n, r, groups)
            # Test the original tuple-of-actions definition, no tag shortcuts.
            good = {a for a in entries if any(d <= req[a] for d in expected)}
            assert good == {a for a in entries if succeeds([a], rows)}
            singles += len(entries)
            for i in range(24):
                cat = rng.sample(entries, 3)
                if i % 2:
                    cat.append(rng.choice(variants))
                assert succeeds(cat, rows) == any(
                    d <= requirements(a) for a in cat for d in expected)
                several += 1
            boxes += 1
    # Remove a tree edge. A constant assignment on the two variable
    # positions now passes, although neither prescribed orientation does.
    a = (0,1,0,1)
    wrong = (0,1,0,0)
    groups = groups_for(a, 2, [(2,3)])
    assert not succeeds([wrong], rows_for(4, 2, groups))
    assert succeeds([wrong], rows_for(4, 2, groups[:-1]))
    print("Disjunctions:", boxes, "families,", singles, "individual actions,",
          several, "mixed catalogues")


def check_neighbors():
    # Independently quotient by the actual survival/separation requirements.
    count = pairs = 0
    for n, r in ((5,1), (6,2), (7,2), (6,3), (7,3), (6,4)):
        up, down = defaultdict(set), defaultdict(set)
        for word in actions(n, r):
            if len(set(word) - {-1}) != r:
                continue
            v = requirements(word)
            for i, a in enumerate(word):
                if a == -1:
                    for b in range(r):
                        up[v].add(requirements(word[:i]+(b,)+word[i+1:]))
                elif word.count(a) > 1:
                    down[v].add(requirements(word[:i]+(-1,)+word[i+1:]))
            d = n - word.count(-1)
            assert len(up[v]) == (n-d)*r
            assert len(down[v]) == d - sum(word.count(b) == 1 for b in range(r))
            count += 1
        assert set(up) == set(down)
        for adj, back in ((up, down), (down, up)):
            for v, ns in adj.items():
                assert all(v in back[u] for u in ns)
                for a, b in combinations(ns, 2):
                    assert back[a] & back[b] == {v}
                    pairs += 1
    print("Degrees and unique common neighbors:", count, "vertices,", pairs, "pairs")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    check_disjunctions()
    check_neighbors()
