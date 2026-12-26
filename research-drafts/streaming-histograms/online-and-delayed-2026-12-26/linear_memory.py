"""Exact checks for the streaming histogram star encoders."""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product
from math import isqrt
from random import Random


def advance(counts):
    """Multiply by the anti-triangular matrix with zero dummy index."""
    result = [0]
    for value in reversed(counts[1:]):
        result.append(result[-1] + value)
    return result


def bounds(vector):
    ratios = [Fraction(x, y) for x, y in zip(advance(vector)[1:], vector[1:])]
    return min(ratios), max(ratios)


def arctan_bounds(x, n=20):
    lower = sum((-1)**j * x**(2 * j + 1) / (2 * j + 1) for j in range(2 * n))
    return lower, lower + x**(4 * n + 1) / (4 * n + 1)


def sine_bounds(x, n=8):
    term = x
    partial = term
    for j in range(1, 2 * n):
        term = -term * x * x / (2 * j * (2 * j + 1))
        partial += term
    return partial, partial - term * x * x / (4 * n * (4 * n + 1))


def circle_bounds():
    lo1, hi1 = arctan_bounds(Fraction(1, 5))
    lo2, hi2 = arctan_bounds(Fraction(1, 239))
    return 16 * lo1 - 4 * hi2, 16 * hi1 - 4 * lo2


def sine_perron_bounds(d):
    pi_lo, pi_hi = circle_bounds()
    low, _ = sine_bounds(pi_lo / (4 * d + 2))
    _, high = sine_bounds(pi_hi / (4 * d + 2))
    return 1 / (2 * high), 1 / (2 * low)


def check_perron():
    for d in range(2, 33):
        counts = [0] + [1] * d
        alternate = [[int(i + j >= d + 1) for j in range(1, d + 1)]
                     for i in range(1, d + 1)]
        for i, j in product(range(d), repeat=2):
            assert sum(a * b for a, b in zip(alternate[i], alternate[j])) == min(i, j) + 1
        for _ in range(25):
            counts = advance(counts)
        lo, hi = bounds(counts)
        formula_lo, formula_hi = sine_perron_bounds(d)
        assert hi - lo < Fraction(1, 10**8)
        assert lo <= formula_hi and formula_lo <= hi
    pi_lo, _ = circle_bounds()
    print(f"Perron formula checked against rational Collatz bounds in 31 sizes; "
          f"2/pi is approximately {float(2 / pi_lo):.12f}.")


def check_orientations():
    checked = 0
    for g in range(2, 7):
        for s in range(1, g + 1):
            edges = [(i, j) for i, j in combinations(range(g), 2) if i < s]
            greedy = list(range(g, g - s, -1)) + [0] * (g - s)
            for assignment in product((0, 1), repeat=len(edges)):
                loads = [int(i < s) for i in range(g)]
                for endpoints, choice in zip(edges, assignment):
                    loads[endpoints[choice]] += 1
                loads.sort(reverse=True)
                assert sum(greedy) == sum(loads)
                assert all(sum(greedy[:k]) >= sum(loads[:k]) for k in range(1, g))
                checked += 1
    print(f"Exact majorization verified for {checked} loop-and-edge orientations.")


def plus(point, coordinate):
    return point[:coordinate] + (point[coordinate] + 1,) + point[coordinate + 1:]


@dataclass(frozen=True)
class Star:
    center: tuple
    vertices: tuple

    def points(self):
        return {plus(self.center, i) for i in self.vertices}

    def children(self):
        order = self.vertices + tuple(i for i in range(len(self.center)) if i not in self.vertices)
        return [Star(plus(self.center, i), tuple(sorted(order[k:])))
                for k, i in enumerate(self.vertices)]


def packed_children(stars, weights, count):
    bins = [[] for _ in range(count)]
    loads = [0] * count
    for child in (child for star in stars for child in star.children()):
        target = min(range(count), key=loads.__getitem__)
        bins[target].append(child)
        loads[target] += weights[len(child.vertices)]
    return [tuple(items) for items in bins], loads


def check_direct_tree():
    checked = 0
    for d, K, horizon in ((2, 2, 8), (3, 3, 7), (4, 3, 6), (5, 4, 6)):
        # Integer weights and an exact rational Perron upper certificate.
        weights = [0] + [1] * d
        for _ in range(12):
            weights = advance(weights)
        _, rho = bounds(weights)
        assert rho < K
        cap = Fraction(K * weights[d], 1) / (K - rho)

        def verify(stars, depth):
            nonlocal checked
            points = set().union(*(star.points() for star in stars))
            load = sum(weights[len(star.vertices)] for star in stars)
            assert load <= cap
            assert len(points) <= Fraction(d * K, 1) / (K - rho)
            if depth == horizon:
                return
            bins, loads = packed_children(stars, weights, K)
            expanded = {plus(point, i) for point in points for i in range(d)}
            assert set().union(*(star.points() for items in bins for star in items)) == expanded
            assert max(loads) <= Fraction(sum(loads), K) + weights[d]
            assert sum(loads) <= rho * load
            # The slot is the index of the exact sum in the node's sorted union.
            states = [sorted(set().union(*(star.points() for star in items))) for items in bins]
            for point in points:
                for mark in range(d):
                    result = plus(point, mark)
                    label = next(label for label, sums in enumerate(states) if result in sums)
                    slot = states[label].index(result)
                    assert states[label][slot] == result
                    checked += 1
            for items in bins:
                if items:
                    verify(items, depth + 1)

        verify((Star((0,) * d, tuple(range(d))),), 1)
    print(f"Direct packed-star tree checked {checked} exact finite state updates.")


def expand(points, d):
    return {plus(point, index) for point in points for index in range(d)}


def stars_by_center(points, d):
    fibers = defaultdict(set)
    for point in points:
        for i in range(d):
            center = point[:i] + (point[i] - 1,) + point[i + 1:]
            fibers[center].add(point)
    return fibers


def check_sparse_instance(F, d):
    m = len(F)
    if not m:
        return
    h = isqrt(m)
    R, large = set(F), []
    while R:
        fibers = stars_by_center(R, d)
        center = max(fibers, key=lambda c: (len(fibers[c]), c))
        if len(fibers[center]) <= h:
            break
        large.append((center, fibers[center]))
        R -= fibers[center]
    k = len(large)
    assert k * k <= m
    successors = defaultdict(list)
    for f in sorted(R):
        for i in range(d):
            successors[plus(f, i)].append(f)
    graph = {x: set() for x in R}
    for predecessors in successors.values():
        for x, y in zip(predecessors, predecessors[1:]):
            assert y not in graph[x]
            graph[x].add(y)
            graph[y].add(x)
    a = len(R)
    lost = a * d - len(successors)
    assert 2 * lost == sum(map(len, graph.values()))
    degrees_squared = sum(len(neighbors)**2 for neighbors in graph.values())
    assert 4 * lost**2 <= a * degrees_squared
    assert degrees_squared <= 2 * lost * (h + 2) + 4 * a * a
    assert lost**2 <= 4 * m * a**2

    full = [expand({center}, d) for center, _ in large]
    U = [expand(cluster, d) for _, cluster in large]
    owners = {}
    for i, (_, cluster) in enumerate(large):
        for center in full[i]:
            if center in cluster or center not in owners:
                owners[center] = i
    seen = set()
    V = []
    for i, points in enumerate(U):
        excluded = expand({c for c in full[i] if owners[c] != i}, d)
        V.append(points - seen - excluded)
        seen |= points
    V0 = set(successors) - set().union(*(expand(centers, d) for centers in full))
    deletion_cost = sum(len(before) - len(after) for before, after in zip(U, V)) + d * a - len(V0)
    assert deletion_cost**2 <= 9 * m**3
    survivors = V0.union(*V)
    for center, piece in stars_by_center(survivors, d).items():
        main = V[owners[center]] if center in owners else V0
        assert len(piece - main) <= k


def check_sparse():
    total = 0
    for d, layer in ((3, 3), (4, 2)):
        points = sorted({tuple(marks.count(i) for i in range(d))
                         for marks in product(range(d), repeat=layer)})
        for sign in product((False, True), repeat=len(points)):
            check_sparse_instance({x for x, use in zip(points, sign) if use}, d)
            total += 1
    rng = Random(20261226)
    d = 8
    for _ in range(192):
        F = set()
        for _ in range(rng.randrange(1, 9)):
            center = (0,) * d
            for _ in range(3):
                center = plus(center, rng.randrange(d))
            F.update(plus(center, i) for i in range(d) if rng.randrange(4) < 3)
        check_sparse_instance(F, d)
        total += 1
    print(f"Sparse coincidence graphs and owner deletions checked on {total} finite sets.")


if __name__ == "__main__":
    check_perron()
    check_orientations()
    check_direct_tree()
    check_sparse()
