"""Direct tests of the two-page rule in alphabet.tex. Python standard library.

Small examples test the assignment rules and the implication for the game.
Their window length and alphabet are chosen separately from asymptotic bounds.
"""
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations
from math import factorial, perm
from random import Random

from fixed import direct, solve
from insertions import delete, insert


def suborder(order, positions):
    rank = {x: j for j, x in enumerate(positions)}
    return tuple(rank[x] for x in order if x in rank)


def make(d, q, horizon, seed=7, paired=True):
    """Use all sorted lists on d+1 types, even when types coincide."""
    rng = Random(seed)
    types = tuple(range(d+1))
    words = {(): {(): ()}}
    families = {(): {()}}
    largest = 0

    @cache
    def projections(t, new):
        assert new not in t
        z = tuple(sorted(t+(new,)))
        return {delete(u, z.index(new)) for u in families[z]}

    for r in range(1, d+1):
        for e in combinations_with_replacement(types, r):
            # Charges come only from the least unused type of this list.
            partner = min(set(types)-set(e))
            tests = []
            for j in range(r):
                s = delete(e, j)
                forbidden = families[s]
                if paired and e[j] not in s and partner < e[j]:
                    if e[j] == sorted(set(types)-set(s))[1]:
                        forbidden = forbidden | projections(s, partner)
                tests.append(forbidden)
            table = {}
            for order in permutations(range(r)):
                p, i = order[:-1], order[-1]
                previous = delete(tuple(range(r)), i)
                prior = words[delete(e, i)][suborder(p, previous)]
                unmarked = insert(prior, i, None)
                blocked = {unmarked[j] for j in p if abs(j-i) <= 4*horizon}
                for k in range(max(len(p)-horizon, 0), len(p)):
                    prefix = p[:k]+(i,)
                    s = tuple(sorted(prefix))
                    earlier = words[tuple(e[z] for z in s)][suborder(prefix, s)]
                    blocked.add(earlier[s.index(i)])
                choices = []
                for a in range(q):
                    if a in blocked:
                        continue
                    w = insert(prior, i, a)
                    if all(delete(w, j) not in tests[j] for j in p):
                        choices.append(w)
                largest = max(largest, q-len(choices))
                if not choices:
                    raise ValueError("insufficient alphabet on this run", e, order)
                table[order] = rng.choice(choices)
            words[e] = table
            families[e] = set(table.values())
    return families, largest


def check_rules(families, d):
    """Test the projection identities after construction, on both sides."""
    bad = 0
    for e, family in families.items():
        assert len(family) == factorial(len(e))
        if e:
            for w in family:
                assert sum(delete(w, j) in families[delete(e, j)]
                           for j in range(len(e))) == 1
        if len(e) < d:
            common = []
            for x in sorted(set(range(d+1))-set(e))[:2]:
                f = tuple(sorted(e+(x,)))
                common.append({delete(w, f.index(x)) for w in families[f]})
            joint = common[0] & common[1]
            assert family <= joint
            bad += len(joint-family)
    return bad


def game(families, d, q, labels):
    n = len(labels)
    tasks = [tuple(zip(e, w)) for e in combinations(range(n), d)
             for w in sorted(families[tuple(labels[x] for x in e)])]
    assert len(tasks) == perm(n, d)
    pivotal = solve(n, d, q, tasks)
    assert pivotal is not None
    if n <= 5:
        assert not direct(n, d, tasks)
        for j in range(len(tasks)):
            assert direct(n, d, tasks[:j]+tasks[j+1:]) == (j in pivotal)
    return len(tasks), len(pivotal)


def run(d, q, h, paired):
    f, blocked = make(d, q, h, paired=paired)
    bad = check_rules(f, d)
    distinct = tuple(range(d+1))
    repeated = (0,)+distinct+(d,)
    scores = [game(f, d, q, labels) for labels in (distinct, repeated)]
    if paired:
        assert not bad and all(n == p for n, p in scores)
    print(d, q, h, paired, "max blocked", blocked, "extra projections", bad,
          "totals and pivotal", scores)
    return bad, scores


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    for d, q, h in ((2, 4, 1), (3, 7, 1), (4, 10, 1), (5, 15, 2)):
        for paired in (False, True):
            run(d, q, h, paired)
