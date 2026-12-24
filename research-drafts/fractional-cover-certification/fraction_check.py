"""Independent exhaustive checks for extracting an approximate obstruction."""
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
from random import Random

from fraction import Evidence, retain
from tolerance import losses


def powerset(items):
    items = tuple(items)
    for k in range(1+len(items)):
        for choice in combinations(items, k):
            yield frozenset(choice)


def hypergraph(edges):
    return {tuple(sorted(e)): {v: {v} for v in sorted(e)}
            for e in sorted(edges, key=lambda s: tuple(sorted(s)))}


def by_covers(edges):
    nodes = frozenset().union(*edges)
    return [z for z in powerset(nodes) if all(e & z for e in edges)]


def by_rules(data):
    return set(frozenset().union(*cells) for cells in product(
        *(menu.values() for menu in data.values())))


def play(data, goal, full, optimal, stats):
    log = []
    decision = retain(data, goal, full, log)
    if isinstance(decision, Evidence):
        assert min(len(k & decision.rows) for k in optimal) >= goal
        stats['evidence'] += 1
    else:
        assert set(decision) == set(data)
        assert len(losses(data, decision)) < full
        stats['rule'] += 1
    stats['rounds'] += len(log)
    stats['longest'] = max(stats['longest'], len(log))
    r = max(map(len, data.values()), default=1)
    used = set()
    prefix = []
    distinguished = defaultdict(set)
    prior = []
    for i, row in enumerate(log):
        if i:
            prev = log[i-1]
            assert row.old == prev.old.union(*prev.edges)
        assert row.paid <= row.old and len(row.paid) < goal
        assert len(row.edges) == 1+(full-goal)//r
        assert sum(len(e) for e in row.edges) == len(set().union(*row.edges))
        # An earlier edge not hit in its projection charges a distinct new row.
        missed = [tail for core, tail in prefix if core.isdisjoint(row.paid)]
        assert len(missed) <= len(row.paid)
        assert all(tail & row.paid for tail in missed)
        stats['excused'] += len(missed)
        assert len(row.records) == len(row.edges)
        assert losses(data, row.rule) & row.old == row.paid
        # Recombination in any previous bundle is legitimate if all its
        # entries at one position are paid now.
        for menu in prior:
            assert any(values <= row.paid for values in menu.values())
        fresh = defaultdict(lambda: defaultdict(set))
        for e, (s, record) in zip(row.edges, row.records):
            assert set(record) == set(data[s]) and set(record.values()) == e
            for a, x in record.items():
                assert x in data[s][a]
                fresh[s][a].add(x)
            assert record[row.rule[s]] not in row.old
            assert e.isdisjoint(row.paid) and 1 <= len(e) <= r
            assert any(all(e & bad for bad in menu.values()) for menu in data.values())
            core, tail = e & row.old, e-row.old
            assert core and tail and not (tail & used)
            prefix.append((core, tail))
            used.update(tail)
        charged = set()
        for s, slots in fresh.items():
            a = row.rule[s]
            prev = distinguished[s, a]
            assert prev <= row.paid and not prev & charged
            stats['recharged'] += len(prev)
            charged.update(prev)
            prev.update(slots[a])
            assert len(set(map(len, slots.values()))) == 1
            if len(slots[a]) > 1:
                stats['wide'] += 1
            prior.append(slots)
    return decision


def tiny():
    stats = Counter()
    for n in range(1, 5):
        for edges in powerset(p for p in powerset(range(n)) if p and len(p) <= 3):
            covers = by_covers(edges)
            t = min(map(len, covers))
            stats['games'] += 1
            for full in {max(1, t), t+1}:
                for goal in {full, max(1, full-1)}:
                    play(hypergraph(edges), goal, full, covers, stats)
    print("hypergraphs", dict(stats))


def broader():
    rng = Random(90531)
    stats = Counter()
    for _ in range(800):
        n = rng.randint(5, 24)
        q = rng.randint(1, 6)
        r = rng.randint(2, 5)
        data = {i: {j: set(rng.sample(range(n), rng.randint(0, n//2)))
                    for j in range(rng.randint(1, r))} for i in range(q)}
        opt = by_rules(data)
        t = min(map(len, opt))
        stats['games'] += 1
        for full in {max(1, t), t+1}:
            for goal in {full, max(1, full*3//5), max(1, full-1)}:
                play(data, goal, full, opt, stats)
    print("tables", dict(stats))


def batches():
    # Repeated disjoint triangles with one private vertex on each edge.
    # Use a larger budget gap so batches must contain several edges.
    stats = Counter()
    for n in range(1, 11):
        edges = [{3*i+a, 3*i+b, 3*n+3*i+j}
                 for i in range(n) for j, (a, b) in enumerate(combinations(range(3), 2))]
        table = hypergraph(edges)
        for goal in sorted({n, n+n//2, 2*n}):
            log = []
            sample = retain(table, goal, 2*n, log)
            assert isinstance(sample, Evidence)
            # Count the minimum on each of the n components separately.
            count = 0
            for j in range(n):
                group = edges[3*j:3*j+3]
                count += min(len(c & sample.rows) for c in by_covers(group))
            assert count >= goal
            stats['games'] += 1
            stats['rounds'] += len(log)
            stats['max batch'] = max([stats['max batch']]+[len(x.edges) for x in log])
    print("copies", dict(stats))


def cube():
    # d=4. Every allowed core is inside a product of maximal projections.
    letters = range(16)
    projections = []
    for family in powerset(letters):
        if all(a & b & c for a, b, c in combinations_with_replacement(family, 3)):
            projections.append(family)
    maximal = [s for s in projections if not any(s < z for z in projections)]
    assert sorted(map(len, maximal)) == [5, 8, 8, 8, 8]
    vertices = tuple(product(letters, repeat=2))
    pairs = {}
    for x, y in combinations(vertices, 2):
        if all(a | b == 15 and (a & b).bit_count() == 1 for a, b in zip(x, y)):
            pairs[x, y] = tuple(a & b for a, b in zip(x, y))
    assert len(Counter(pairs.values())) == 16
    assert set(Counter(pairs.values()).values()) == {32}
    best = 0
    for left, right in product(maximal, repeat=2):
        frame = set(product(left, right))
        induced = [(x, y) for x, y in pairs if x in frame and y in frame]
        assert len(set().union(*induced)) == 2*len(induced)
        best = max(best, len(frame)-len(induced))
    assert best == 40 and len(vertices)-best == 216
    print("cube", len(projections), "projections,", len(pairs), "private rows, cost", 256-best)


if __name__ == "__main__":
    tiny()
    broader()
    batches()
    cube()
