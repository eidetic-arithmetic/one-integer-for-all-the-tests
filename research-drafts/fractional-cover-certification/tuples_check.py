"""Test the lower examples with actual unordered failures and legal replies.

Each node is a list of regular reports. Its entries are indexed by the
next page. At an internal node a missing task can always escape. At the
last choice this is no longer possible. Check all the resulting leaf masks.
"""

from itertools import combinations, permutations, product
from math import prod
from random import Random


def union(items):
    v = 0
    for m in items:
        v |= m
    return v


def check_pages(n, d, sizes, repeat=1, extra=0):
    path = tuple(range(d))
    family = list(map(frozenset, combinations(range(n), d)))
    colors = [(0,) + p for p in permutations(range(1, n), d - 1)]
    colors.remove(path)
    rank = len(colors) + 1
    assert rank >= 3
    blocks = [
        [c for c in colors if c[:i] == path[:i] and c[i] != path[i]]
        for i in range(1, d)
    ]
    sizes = dict(zip(colors, sizes, strict=True))
    t = repeat * (1 + 2 * sum(x - 1 for x in sizes.values())) + extra
    counter = 0
    bad = dict.fromkeys(family, 0)

    def stack(c, count=repeat):
        nonlocal counter
        a = ((1 << count) - 1) << counter
        counter += count
        bad[frozenset(c)] |= a
        return a

    clauses = []
    if extra:
        clauses.append({c: stack(c, extra) for c in colors + [path]})
    groups = {}
    costs = {}

    def edge(i, x, j, y):
        clauses.append(
            {c: x if c == i else y if c == j else stack(c) for c in colors + [path]}
        )

    for c in colors:
        i, j = [k for k in colors + [path] if k != c][:2]
        a = sizes[c]
        xs = [stack(c) for _ in range(a)]
        groups[c] = xs
        z = [stack(i) for _ in range(a - 1)]
        w = [stack(j) for _ in range(a - 1)]
        first = len(clauses)
        for k in range(a - 1):
            edge(i, z[k], j, w[k])
            edge(c, xs[k], i, z[k])
            edge(c, xs[k + 1], j, w[k])
            if k:
                edge(j, w[k - 1], i, z[k])
        # Independent price with the core bits fixed. Select a flag subset.
        # Each unhit edge can only be met with its own private stack.
        assert a <= 5
        costs[c] = {}
        choices = xs + z + w
        for bits in product((0, 1), repeat=len(choices)):
            paid = union(x for b, x in zip(bits, choices, strict=True) if b)
            pay = paid
            for row in clauses[first:]:
                if not paid & union(row.values()):
                    pay |= next(v for v in row.values() if not v & union(choices))
            keep = tuple(x for x in xs if not paid & x)
            if keep not in costs[c] or costs[c][keep].bit_count() > pay.bit_count():
                costs[c][keep] = pay
        assert all(
            pay.bit_count() == repeat * (2 * a - 2 + int(not keep))
            for keep, pay in costs[c].items()
        )

    def actions(prefix):
        return [p for p in range(n) if p not in prefix]

    # All suffixes of a chain report and all departures in the tuple
    # experiment use a single subsequent report at each purchase.
    def fixed(prefix, labels):
        if len(prefix) == d:
            return labels[prefix]
        return [{p: fixed(prefix + (p,), labels) for p in actions(prefix)}]

    private = {}

    def on_path(i, key):
        if i == len(blocks):
            private[key] = stack(path)
            return private[key]
        prefix = path[: i + 1]
        out = []
        for choice in product(*(groups[c] for c in blocks[i])):
            labels = dict(zip(blocks[i], choice, strict=True))
            out.append(
                {
                    p: on_path(i + 1, key + choice)
                    if p == path[i + 1]
                    else fixed(prefix + (p,), labels)
                    for p in actions(prefix)
                }
            )
        return out

    root = [fixed((0,), C)[0] for C in clauses] + on_path(0, ())
    uncolored = union(stack(e, t) for e in family if 0 not in e)
    all_rows = (1 << counter) - 1
    assert len(private) == prod(sizes.values())
    assert sum(v.bit_count() for v in bad.values()) == counter
    assert union(bad.values()) == all_rows
    assert all(v.bit_count() >= t for v in bad.values())
    assert not uncolored & union(bad[e] for e in family if 0 in e)

    # Determine which tasks give which reports by taking unions upwards.
    # Then follow every regular transcript downwards, computing losses
    # directly from the unordered bad sets, not the intended labels.
    possible = {}
    alphabet = 0

    def responses(node):
        nonlocal alphabet
        if isinstance(node, int):
            return node
        alphabet = max(alphabet, len(node) + 2)
        masks = [
            union(responses(child) for child in report.values()) for report in node
        ]
        possible[id(node)] = masks
        return union(masks)

    assert responses(root) == all_rows & ~uncolored
    assert alphabet < 3 + len(clauses) + max(
        prod(sizes[c] for c in block) for block in blocks
    )
    leaves = 0

    def replay(node, prefix, live):
        nonlocal leaves
        if isinstance(node, int):
            leaves += 1
            loss = live & bad[frozenset(prefix)]
            assert loss == node
            return loss
        masks = possible[id(node)]
        absent = live & ~union(masks)
        first, second = [e for e in family if set(prefix) <= e][:2]
        # Two rescue reports. Ignore later answers and finish the named set.
        escape_1 = absent & ~bad[first]
        escape_2 = absent & bad[first]
        assert not escape_2 & bad[second]
        assert escape_1 | escape_2 == absent
        compiled = []
        for report, seen in zip(node, masks, strict=True):
            assert list(report) == actions(prefix)
            compiled.append(
                [
                    replay(child, prefix + (p,), live & seen)
                    for p, child in report.items()
                ]
            )
        return compiled

    tree = replay(root, (0,), all_rows)

    def can(node, pay):
        if isinstance(node, int):
            return not node & ~pay
        return all(any(can(child, pay) for child in report) for report in node)

    # Check both directions of the tuple interpretation on random payments.
    rng = Random(6531)
    for _ in range(100):
        pay = all_rows
        for xs in list(groups.values()) + [private.values()]:
            for x in xs:
                if rng.randrange(2):
                    pay ^= x
        assert can(tree, pay) == all(
            (union(key) | v) & pay for key, v in private.items()
        )

    # Enumerate every choice of unpaid positions for small examples.
    order = [c for block in blocks for c in block]
    patterns = 0
    if sum(sizes.values()) <= 13:
        best = counter
        for keep in product(*(costs[c] for c in order)):
            patterns += 1
            pay = union(costs[c][s] for c, s in zip(order, keep, strict=True))
            pay |= union(private[key] for key in product(*keep))
            if extra:
                pay |= clauses[0][path]
            assert can(tree, pay)
            best = min(best, pay.bit_count())
        assert best == t

    # For each proposed private stack test feasibility at t and failure
    # with one copy missing. The same policy now pays t-1 on its deletion.
    for key, v in private.items():
        pay = v | union(costs[c][(x,)] for c, x in zip(order, key, strict=True))
        if extra:
            pay |= clauses[0][path]
        assert pay.bit_count() == t
        assert can(tree, pay)
        assert not can(tree, pay ^ (v & -v))

    print(
        n,
        d,
        tuple(map(len, blocks)),
        alphabet,
        t,
        counter,
        leaves,
        patterns,
        len(private) * repeat,
    )


if __name__ == "__main__":
    check_pages(4, 2, [3, 4], 2, 1)
    check_pages(4, 3, [2] * 5)
    check_pages(4, 3, [2] * 4 + [3], 3, 2)
    check_pages(5, 3, [2] * 11)
    check_pages(5, 4, [2] * 3 + [1] * 14 + [2] * 6)
