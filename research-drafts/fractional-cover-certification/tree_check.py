"""Enumerate complete policies and check every possible replacement depth.

The leaf losses are arbitrary. No page structure or symmetry is imposed.
Each history comes just before a report, including the initial root.
"""

from itertools import product
from math import prod
from random import Random


def union(values):
    mask = 0
    for x in values:
        mask |= x
    return mask


def first_bits(mask, count):
    out = 0
    for _ in range(count):
        assert mask
        out |= mask & -mask
        mask &= mask - 1
    return out


class Game:
    def __init__(self, shape, q, n, rng):
        self.rank = prod(shape)
        self.height = len(shape)
        self.children = []
        self.visitors = []
        self.marks = set()
        self.reservations = set()
        self.used = set()
        self.charge = 0
        self.matches = 0
        if not shape:
            F = sum(1 << i for i in range(n) if rng.random() < 0.23)
            self.policies = [(F, ())]
            self.clauses = [(F,)]
            return
        self.policies = []
        self.clauses = []
        choices = []
        for _ in range(q):
            group = [Game(shape[1:], q, n, rng) for _ in range(shape[0])]
            self.children.extend(group)
            choices.append(
                [(sub, mask, path) for sub in group for mask, path in sub.policies]
            )
            for front in product(*(sub.clauses for sub in group)):
                self.clauses.append(sum(front, ()))
        for moves in product(*choices):
            self.policies.append((union(x[1] for x in moves), moves))

    def bottom(self, C, Z, n, cost):
        t = C.bit_count()
        claimed = 0
        weights = []
        for i, front in enumerate(self.clauses):
            parts = [F & ~C for F in front if not F & ~Z]
            if not all(parts):
                continue
            k = len(parts)
            assert 0 < k < self.rank and (i, k) not in self.used
            self.used.add((i, k))
            left = [D & ~claimed for D in parts]
            w = min(v.bit_count() for v in left)
            reserved = [first_bits(D, w) for D in left]
            claimed |= union(reserved)
            weights.append((w, reserved))
        assert claimed.bit_count() >= cost
        # Trim at the common budget. Each retained block is still
        # outside C, and it still belongs to its original option.
        keep = min(cost, sum(w for w, _ in weights))
        budget = 0
        blocks = []
        for w, group in weights:
            a = min(w, keep)
            keep -= a
            if a:
                budget += a * len(group)
                blocks.append((a, [first_bits(D, a) for D in group]))
        assert budget >= cost and keep == 0
        if blocks:
            events = {
                S
                for S in range(1 << n)
                if not S & C and any(all(S & D for D in group) for _, group in blocks)
            }
            assert self.reservations.isdisjoint(events)
            self.reservations.update(events)
            assert all(S & P for S in events for P in self.visitors)
            score = sum(t ** (n - S.bit_count()) for S in events)
            mass = sum(
                a ** len(group) * (2 * t) ** (self.rank - 1 - len(group))
                for a, group in blocks
            )
            assert 6 * (2 * t) ** (self.rank - 1) * score >= mass * (t + 1) ** n

    def visit(self, C, Z, n, trace):
        t = C.bit_count()
        old = [P & ~C for P, _ in self.policies if not P & ~Z]
        if not self.visitors:
            trace[self.height] += t
            cost = t
        else:
            cost = min(w.bit_count() for w in old)
            if self.height == 1:
                self.bottom(C, Z, n, cost)
            self.charge += cost
            trace[self.height] += cost
            taken = 0
            edges = []
            for front in self.clauses:
                assert len(front) == self.rank
                assert any(not F & ~C for F in front)
                # Delete unvisited leaf requirements. Greedily pick a
                # distinct edge in each remaining Cartesian product.
                parts = [F & ~C & ~taken for F in front if not F & ~Z]
                assert parts
                if not all(parts):
                    continue
                assert len(parts) < self.rank
                while all(parts):
                    edge = union(v & -v for v in parts)
                    parts = [v & ~edge for v in parts]
                    assert edge and not edge & C
                    assert all(P & edge for P in self.visitors)
                    assert not taken & edge
                    edges.append(edge)
                    taken |= edge
            assert any(not w & ~taken for w in old)
            assert cost <= taken.bit_count()
            assert taken.bit_count() <= (self.rank - 1) * len(edges)
            self.matches += len(edges)
            if edges:
                assert len(edges) <= t
                events = {
                    S
                    for S in range(1 << n)
                    if not S & C and any(S & e == e for e in edges)
                }
                assert self.marks.isdisjoint(events)
                self.marks.update(events)
                # Exact probability with independent marking probability 1/(t+1).
                score = sum(t ** (n - S.bit_count()) for S in events)
                assert (
                    6 * (t + 1) ** (self.rank - 1) * score >= len(edges) * (t + 1) ** n
                )
        self.visitors.append(C)
        return cost

    def check(self, t):
        assert self.charge <= 6 * (self.rank - 1) * (t + 1) ** (self.rank - 1)
        assert self.matches <= 6 * (t + 1) ** (self.rank - 1)
        return self.matches + sum(c.check(t) for c in self.children)


def record(node, path, C, Z, n, trace):
    here = node.visit(C, Z, n, trace)
    if node.height == 1:
        return here
    return min(here, sum(record(child, nxt, C, Z, n, trace) for child, _, nxt in path))


def trial(shape, q, n, rng):
    game = Game(shape, q, n, rng)
    prices = {C.bit_count() for C, _ in game.policies}
    t = min(prices)
    rules = [(C, path) for C, path in game.policies if C.bit_count() == t]
    rng.shuffle(rules)
    Z = 0
    many = 0
    for C, path in rules:
        if not C & ~Z:
            continue
        many += 1
        trace = [0] * (len(shape) + 1)
        cheapest = record(game, path, C, Z, n, trace)
        assert min(trace[1:]) >= cheapest >= (C & ~Z).bit_count()
        Z |= C
    assert Z == union(C for C, _ in rules)
    assert all(
        any(not F & ~C for F in front) for C, _ in rules[:3] for front in game.clauses
    )
    return len(game.policies), many, game.check(t)


def main():
    rng = Random(153079)
    for shape, q, reps in [
        ((4,), 4, 250),
        ((2, 2), 2, 250),
        ((2, 3), 2, 150),
        ((3, 2), 3, 35),
        ((2, 2, 2), 2, 8),
    ]:
        rows = [trial(shape, q, 8, rng) for _ in range(reps)]
        print(shape, q, reps, *(sum(v) for v in zip(*rows, strict=True)))


if __name__ == "__main__":
    main()
