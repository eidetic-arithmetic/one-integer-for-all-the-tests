"""Exact development experiments. Run with assertions enabled."""
from itertools import combinations, product
from math import inf
from random import Random


def subsets(items):
    items = tuple(items)
    for size in range(len(items) + 1):
        yield from map(frozenset, combinations(items, size))


def union_price(tasks, families, prices):
    return min((sum(prices[p] for p in frozenset().union(*choices))
                for choices in product(*(families[x] for x in tasks))), default=inf)


def direct(tasks, families, prices):
    # Bit masks, independent of the subset iterator and set union calculation.
    best = inf
    for mask in range(1 << len(prices)):
        if all(any(all(mask >> p & 1 for p in w) for w in families[x])
               for x in tasks):
            best = min(best, sum(c for i, c in enumerate(prices) if mask >> i & 1))
    return best


def check(families, prices):
    tasks = range(len(families))
    classes = list(subsets(tasks))
    cost = {s: union_price(s, families, prices) for s in classes}
    for s in classes:
        assert direct(s, families, prices) == cost[s]
        for x in s:
            assert cost[s - {x}] <= cost[s]
            more = list(families)
            more[x] = (*more[x], frozenset({0}))
            assert union_price(s, more, prices) <= cost[s]
    previous = set()
    for b in range(sum(prices) + 2):
        good = {s for s in classes if cost[s] <= b}
        assert previous <= good
        previous = good
        bad = []
        for s in classes:
            if s not in good and not any(t <= s for t in bad):
                bad.append(s)
        for obs in product(range(3), repeat=len(families)):
            split = all(len({obs[x] for x in t}) > 1 for t in bad)
            assert split == all(frozenset(x for x in tasks if obs[x] == y)
                                in good for y in set(obs))
    return cost


def main():
    assert __debug__
    pairs = [(frozenset({0, i}),) for i in (1, 2, 3)]
    full = frozenset(range(3))
    cost = check(pairs, [1]*4)
    assert {v for s, v in cost.items() if len(s) == 2} == {3}
    assert cost[full] == 4 and max(cost[full-{2}], cost[frozenset({2})]) == 3
    assert check([w+({4},) for w in pairs], [1]*5)[full] == 1
    assert check([()], [1])[frozenset({0})] == inf
    free = check(pairs+[(set(),)], [1]*4)
    assert all(free[s | {3}] == cost[s] for s in cost)
    dbl = check(pairs, [2]*4)
    assert dbl[full] == 8 and 1+max(dbl[full-{2}], dbl[frozenset({2})]) == 7
    rng = Random(2312)
    for n in range(1, 7):
        pages = list(subsets(range(n)))
        for _ in range(16):
            f = [rng.sample(pages, rng.randrange(min(4, len(pages)+1)))
                 for _ in range(3)]
            check(f, [rng.randint(1, 3) for _ in range(n)])
    print("Six fixtures and 96 seeded libraries passed")


if __name__ == "__main__":
    main()
