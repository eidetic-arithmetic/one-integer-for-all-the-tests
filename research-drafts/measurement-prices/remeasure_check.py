"""Checks of remeasure.py against deletion masks and failed alternatives."""
from bisect import insort
from itertools import product, combinations, permutations
from math import inf
from random import Random

from remeasure import bounds, collect, plan, recover


def brute(rows, weights, radii, e):
    """Enumerate all error positions without using an order statistic."""
    readings = [(i, x) for i, row in enumerate(rows) for x in row]
    low, high = inf, -inf
    for removed in combinations(range(len(readings)), min(e, len(readings))):
        a, b = [-inf]*len(rows), [inf]*len(rows)
        for j, (i, x) in enumerate(readings):
            if j not in removed:
                a[i] = max(a[i], x-radii[i])
                b[i] = min(b[i], x+radii[i])
        if all(x <= y for x, y in zip(a, b)):
            low = min(low, sum(x*t for x, t in zip(a, weights)))
            high = max(high, sum(x*t for x, t in zip(b, weights)))
    return low, high


def exhaustive():
    examples = [([1, 3], [1, 1], [1, 1], 2, 0),
                ([2, 1], [0, 1], [5, 1], 2, 0),
                ([1, 2], [1, 1], [3, 2], 2, 1),
                ([1, 3, 2], [0, 1, 1], [6, 4, 1], 1, 2)]
    count = 0
    for weights, radii, prices, e, slack in examples:
        n = len(prices)
        max_reads = (e+1)*n+e
        worst = 0
        checked = set()
        limit = plan(weights, radii, prices, e, slack)[0]
        for stream in product((-4, 0, 1, 4), repeat=max_reads):
            it = iter(stream)
            seen = [[] for _ in prices]

            def ask(i):
                y = next(it)
                seen[i].append(y)
                return y

            try:
                rows = collect(ask, weights, radii, prices, e, slack)
                ans = bounds(rows, weights, radii, e)
            except ValueError:
                rows = tuple(tuple(sorted(row)) for row in seen)
                ans = (inf, -inf)
            if rows in checked:
                continue
            checked.add(rows)
            assert ans == brute(rows, weights, radii, e)
            if ans[0] <= ans[1]:
                assert ans[1]-ans[0] <= 2*(sum(w*r for w, r in zip(weights, radii))+slack)
                cost = sum(len(v)*c for v, c in zip(rows, prices))
                worst = max(worst, cost)
                assert cost <= limit
        count += len(checked)
        print("streams", 4**max_reads, "distinct records", len(checked),
              "largest observed price", worst, "limit", limit)
    print("checked all deletion masks on", count, "different terminal records")


def compare():
    # Generate the same tables for the three variants. Only the policy
    # assigning the extra reports changes.
    rng = Random(24)
    totals = [0]*3
    for e in range(1, 6):
        for d in range(2, 7):
            for _ in range(400):
                w = [rng.randint(1, 7) for i in range(d)]
                r = [rng.randint(1, 5) for i in range(d)]
                start = [sorted(rng.randint(0, 2*x) for j in range(e+1)) for x in r]
                more = [rng.randint(0, 5) for j in range(e)]
                target = 2*sum(a*b for a, b in zip(w, r))
                for mode in range(3):
                    rows = [a[:] for a in start]
                    for z in more:
                        if mode == 0:
                            scores = [w[i]*(a[e]-a[-e-1]) for i, a in enumerate(rows)]
                        elif mode == 1:
                            scores = [w[i]*(a[e]-a[0]) for i, a in enumerate(start)]
                        else:
                            scores = [w[i]*(a[-1]-a[0]) for i, a in enumerate(rows)]
                        i = max(range(d), key=scores.__getitem__)
                        if not scores[i]:
                            break
                        insort(rows[i], z)
                    lo, hi = bounds(rows, w, r, e)
                    totals[mode] += hi-lo > target
                    if not mode:
                        it = iter([x for a in start for x in a]+more)
                        out = recover(lambda _: next(it), w, r, [1]*d, e)
                        assert (lo, hi) == (out.lower, out.upper)
    print("10,000 common inputs, failures for updated, frozen and untrimmed", totals)
    assert not totals[0] and min(totals[1:]) > 0


def mistakes():
    # Preserve the first failures from a preliminary run on separate samples.
    lost = [([[2, 3, 4, 4, 4], [0, 2, 3]], [3, 2], [4, 2], 33, 32),
            ([[4, 6, 7], [0, 3, 4, 4, 4]], [5, 5], [5, 3], 85, 80)]
    for rows, w, r, actual, target in lost:
        lo, hi = brute(rows, w, r, 2)
        assert hi-lo == actual > target == 2*sum(a*b for a, b in zip(w, r))


def prices():
    count = 0
    for d in range(1, 5):
        for costs in product(range(1, 6), repeat=d):
            best = min(max(a-sum(seq[i+1:]) for i, a in enumerate(seq))
                       for seq in permutations(costs))
            for slack in range(d+1):
                for e in (1, 2, 3):
                    w, r = list(range(1, d+1)), [1]*d
                    forced = (e+1)*sum(costs)+e*max([best]+list(costs[slack:]))
                    assert plan(w, r, costs, e, slack)[0] == forced
                    count += 1
    print(count, "price bounds against every possible order of the first e+1 repetitions")


def random_prices():
    rng = Random(674126)
    for t in range(5000):
        e, d = rng.randrange(5), rng.randrange(1, 6)
        w = [rng.randrange(1, 5) for _ in range(d)]
        r = [rng.randrange(5) for _ in range(d)]
        p = [rng.randrange(1, 21) for _ in range(d)]
        x = [rng.randrange(-100, 100) for _ in range(d)]
        bad = set(rng.sample(range((e+1)*d+e), e))
        seq = iter(range((e+1)*d+e))

        def read(i):
            z = 500 if next(seq) in bad else r[i]
            return x[i]+rng.randint(-z, z)

        result = recover(read, w, r, p, e, rng.randrange(12))
        assert result.lower <= sum(a*b for a, b in zip(w, x)) <= result.upper
        if t < 200:
            assert brute(result.reports, w, r, e) == (result.lower, result.upper)
    print("5,000 mixed prices and allowances, 200 additional deletion checks")


if __name__ == "__main__":
    mistakes()
    exhaustive()
    prices()
    random_prices()
    compare()
