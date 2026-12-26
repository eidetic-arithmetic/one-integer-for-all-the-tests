"""Pivotal tasks in a fixed-annotation game. No third-party packages."""
from collections import defaultdict
from functools import cache
from itertools import combinations, permutations, product
from math import comb, perm
from random import Random


def solve(n, d, q, tasks):
    """Return None on success, otherwise all single deletions allowing a win.

    Each task is a tuple of (page, symbol) pairs, one per page on its
    unique failed set. Position keys forget order. A loss with no single
    repair is the empty frozenset, different from None.
    """
    last = defaultdict(list)
    for task_id, word in enumerate(tasks):
        assert len(word) == len({i for i, _ in word}) == d
        assert all(0 <= i < n and 0 <= b < q for i, b in word)
        for i, _ in word:
            key = tuple(sorted((j, b) for j, b in word if i != j))
            last[key, i].append(task_id)

    @cache
    def pivotal(position):
        used = {i for i, _ in position}
        single = set()
        for i in range(n):
            if i in used:
                continue
            if len(position) == d-1:
                blocked = last.get((position, i))
                if not blocked:
                    return None
                if len(blocked) == 1:
                    single.update(blocked)
            else:
                bad = [child for b in range(q)
                       if (child := pivotal(tuple(sorted((*position, (i, b)))))) is not None]
                if not bad:
                    return None
                single.update(frozenset.intersection(*bad))
        return frozenset(single)

    answer = pivotal(())
    pivotal.cache_clear()
    return answer


def direct(n, d, tasks):
    """Brute-force policy search, used to check solution with single deletions."""
    def win(used, possible):
        for i in range(n):
            if i in used:
                continue
            relevant = [w for w in possible if i in w]
            if len(used) == d-1:
                if not relevant:
                    return True
            elif all(win(used | {i}, [w for w in relevant if w[i] == b])
                     for b in {w[i] for w in relevant}):
                return True
        return False
    return win(set(), list(map(dict, tasks)))


def test_solver():
    rng = Random(123)
    tests = 0
    for n, d, q in ((3, 2, 2), (4, 3, 2), (4, 3, 3), (5, 4, 2)):
        all_words = [tuple(zip(e, w)) for e in combinations(range(n), d)
                     for w in product(range(q), repeat=d)]
        for _ in range(32):
            tasks = rng.sample(all_words, rng.randrange(2*len(list(combinations(range(n), d)))+5))
            res = solve(n, d, q, tasks)
            assert (res is None) == direct(n, d, tasks)
            for i in range(len(tasks)):
                assert (res is None or i in res) == direct(n, d, tasks[:i]+tasks[i+1:])
            tests += 1+len(tasks)
    print("Backwards induction checked against", tests, "direct policy searches")


def binary(m):
    """Three equal parts of size 2**h - 1. Generate the elementary failures."""
    assert m >= 3 and not m & (m+1)
    for e in combinations(range(3*m), 3):
        parts = {i//m for i in e}
        if len(parts) == 1:
            x, y, z = [i % m + 1 for i in e]
            words = [()] if x ^ y ^ z == 0 else [(i,) for i in e]
        elif len(parts) == 2:
            i, j = next((a, b) for a, b in combinations(e, 2) if a//m == b//m)
            k, = set(e) - {i, j}
            words = [(), (i,), (j,), (i,k), (j,k)]
        else:
            k = e[sum(i % m for i in e) % 3]
            i, j = sorted(set(e) - {k})
            words = [(i,), (j,), (i,k), (j,k)]
        for w in words:
            yield tuple((v, int(v in w)) for v in e)


def three(n):
    """One designated pair per chosen triple, different from its third vertex."""
    size = n if n % 2 else n-1
    h = size//2
    a = {(i, j): 1 if (j-i) % size <= h else 2
         for i in range(size) for j in range(size) if i != j}
    mark = {}
    for i in range(size):
        for r in range(1, h+1):
            j = (i+r) % size
            mark[frozenset((i, j))] = (j+h if r < h else i+1) % size
    if n > size:
        for i in range(size):
            a[size, i] = 1
            a[i, size] = 1 if i == 0 else 2
            mark[frozenset((size, i))] = (i-1) % size
        mark[frozenset((0, h))] = size
    assert set(mark.values()) == set(range(n))
    assert len({p | {k} for p, k in mark.items()}) == len(mark) == comb(n, 2)
    assert all(a[i, k] != a[j, k] for (i, j), k in mark.items())
    for i, j, k in permutations(range(n), 3):
        last = 0 if mark[frozenset((i, k))] == j else 3-a[i, k]
        yield ((i, 0), (j, a[i, j]), (k, last))


def cyclic():
    """Four pages and four symbols, by rotation of six orders."""
    table = {(1, 2): (1, 1), (1, 3): (1, 0), (2, 1): (2, 0),
             (2, 3): (2, 2), (3, 1): (1, 2), (3, 2): (1, 3)}
    for i, j, k in permutations(range(4), 3):
        a, b = table[(j-i) % 4, (k-i) % 4]
        yield ((i, 0), (j, a), (k, b))


def designated(n, d, seed, alter=True):
    """Sample the order construction. No assumption that n is large enough."""
    rng = Random(seed)
    c = {}
    for p in range(d):
        for order in permutations(range(n), p+1):
            prefix, i = order[:-1], order[-1]
            used = {c[prefix[:j], i] for j in range(p)}
            c[prefix, i] = rng.choice(sorted(set(range(d)) - used)) if p else 0
    for e in combinations(range(n), d):
        mark = rng.choice(e)
        words = []
        for order in permutations(e):
            a, j, k, i = order[:-3], *order[-3:]
            w = {v: c[order[:r], v] for r, v in enumerate(order)}
            if alter and mark == i and c[a+(i,), k] != c[a+(j,), k]:
                w[i] = c[a, i]
            words.append(w)
        for order in permutations(e):
            assert sum(all(w[v] == c[order[:r], v] for r, v in enumerate(order[:-1]))
                       for w in words) == 1
        for w in words:
            yield tuple(w.items())


def test_constructions():
    assert solve(4, 3, 4, list(cyclic())) == set(range(24))
    for n in range(5, 20):
        tasks = list(three(n))
        assert solve(n, 3, 3, tasks) == set(range(perm(n, 3)))
        if n == 5:
            assert not direct(n, 3, tasks)
            assert all(direct(n, 3, tasks[:i]+tasks[i+1:]) for i in range(60))
    print("Every order critical on four pages with four symbols and on 5–19 with three")
    for m in (3, 7, 15):
        n = 3*m
        tasks = list(binary(m))
        assert len(tasks) == 4*comb(n, 3) + 5*n*n*(n-3)//54
        assert solve(n, 3, 2, tasks) == set(range(len(tasks)))
        print(n, "binary pages:", len(tasks), "pivotal tasks")
    for n, d in ((9, 3), (8, 4), (7, 5)):
        for alter in (False, True):
            tasks = list(designated(n, d, 4927, alter))
            assert len(tasks) == perm(n, d)
            res = solve(n, d, d, tasks)
            assert res is not None
            print(f"{n} pages, depth {d}, alter={alter}: {len(res)} pivotal of {len(tasks)}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    test_solver()
    test_constructions()
