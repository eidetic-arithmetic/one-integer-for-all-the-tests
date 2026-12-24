"""A five-symbol certificate through six purchases. Verification needs no solver.

Run with --find as an optional search experiment using OR-Tools. The particular
witness a solver returns can change across versions. Only check() is used in
the proof. The order in every row is lexicographic parent, then insertion gap.
"""
from collections import Counter
from itertools import product
from math import factorial
from random import Random

from insertions import delete, insert, lines


CERTIFICATE = (
    "0",
    "31",
    "230213",
    "423214023142302444221424",
    "142101444321444321444244441024041444403313230014431432410320"
    "014231404201441024000231040342104240414300214212420144100210",
)


def verify(parents, children, q, r):
    assert len(set(children)) == len(children) == factorial(r)
    owners = Counter()
    for child in children:
        assert len(child) == r and all(0 <= a < q for a in child)
        good = [(delete(child, i), i) for i in range(r) if delete(child, i) in parents]
        assert len(good) == 1
        owners.update(good)
    assert owners == Counter(product(parents, range(r)))


def check(rows=CERTIFICATE, q=5):
    parents = {()}
    for r, row in enumerate(rows, 1):
        children = [insert(w, i, int(a)) for (w, i), a in
                    zip(product(sorted(parents), range(r)), row, strict=True)]
        verify(parents, children, q, r)
        parents = set(children)
    baskets = list(lines(tuple(sorted(parents)), q))
    assert all(baskets)
    verify(parents, [b[0] for b in baskets], q, len(rows)+1)
    return Counter(map(len, baskets))


def draw(rng, q, last):
    parents = {(0,)}
    rows = ["0"]
    for r in range(2, last+1):
        baskets = tuple(lines(tuple(sorted(parents)), q))
        if not all(baskets):
            return rows, baskets
        children = [rng.choice(opts) for opts in baskets]
        rows.append("".join(str(w[i % r]) for i, w in enumerate(children)))
        parents = set(children)
    return rows, tuple(lines(tuple(sorted(parents)), q))


def control():
    rng = Random(1)
    stopped = Counter()
    for _ in range(1000):
        rows, baskets = draw(rng, 5, 5)
        stopped[len(rows)+1 if not all(baskets) else 7] += 1
    print("First empty basket", dict(sorted(stopped.items())))
    assert stopped == {5: 351, 6: 649}


def choose(baskets, q, d):
    """Select level d-1 while requiring a legal insertion at every next gap."""
    from ortools.sat.python import cp_model

    model = cp_model.CpModel()
    keep = {w: model.new_bool_var("") for b in baskets for w in b}
    for b in baskets:
        model.add_exactly_one(keep[w] for w in b)
    for w, v in keep.items():
        for i in range(d):
            options = []
            for a in range(q):
                u = insert(w, i, a)
                bad = {delete(u, j) for j in range(d) if j != i}
                if w in bad:
                    continue
                rivals = [keep[t] for t in bad if t in keep]
                if not rivals:  # always legal
                    break
                if len(rivals) == 1:
                    options.append(~rivals[0])
                else:
                    free = model.new_bool_var("")
                    model.add_bool_and([~t for t in rivals]).only_enforce_if(free)
                    options.append(free)
            else:
                model.add_bool_or([~v]+options)
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = 2
    if solver.solve(model) in (cp_model.FEASIBLE, cp_model.OPTIMAL):
        return "".join(str(next(w for w in b if solver.boolean_value(keep[w]))[i % (d-1)])
                       for i, b in enumerate(baskets))
    return None


def search():
    rng = Random(17)
    for trial in range(1, 51):
        rows, baskets = draw(rng, 5, 4)
        if all(baskets) and (row := choose(baskets, 5, 6)):
            rows.append(row)
            print("Trial", trial, rows, check(rows))
            return
    print("No witness in the search allowance")


if __name__ == "__main__":
    from sys import argv
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    counts = check()
    assert counts == {1: 274, 2: 331, 3: 109, 4: 6}
    print("Sixth-level choices", dict(sorted(counts.items())))
    if "--control" in argv:
        control()
    if "--find" in argv:
        search()
