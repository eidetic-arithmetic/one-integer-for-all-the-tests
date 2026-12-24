"""Small games. Compare obstruction propagation with actual policy search."""
from itertools import combinations, product
from random import Random

from finite import subsets


def minimal(family):
    out = []
    for s in sorted(set(family), key=len):
        if not any(t <= s for t in out):
            out.append(s)
    return out


def obstructions(worlds, state, budget, rules):
    # Each action yields a menu of ways to refute it.
    accepted, moves = rules(state)
    menus = [[frozenset([x]) for x in worlds - accepted]]
    for cost, branches in moves:
        if cost <= budget:
            menus.append(minimal(t for domain, child in branches
                                 for t in obstructions(worlds & domain, child,
                                                       budget-cost, rules)))
    return minimal(frozenset().union(*choices) for choices in product(*menus))


def wins(tasks, state, budget, rules):
    accepted, moves = rules(state)
    return tasks <= accepted or any(
        cost <= budget and all(wins(tasks & domain, child, budget-cost, rules)
                               for domain, child in branches)
        for cost, branches in moves)


def games():
    rng = Random(2312)
    worlds = frozenset(range(5))
    for _ in range(50):
        table = {}
        for s in range(4):
            moves = []
            for a in range(rng.randrange(4)):
                reports = [rng.randrange(1, 4) for x in worlds]
                moves.append((rng.randint(1, 2), [
                    ({x for x in worlds if reports[x] & bit}, rng.randrange(4))
                    for bit in (1, 2)]))
            table[s] = {x for x in worlds if rng.randrange(2)}, moves
        for b in range(4):
            bad = obstructions(worlds, 0, b, table.get)
            for c in subsets(worlds):
                assert wins(c, 0, b, table.get) == (not any(t <= c for t in bad))
    # Page 0 unlocks a diagnostic that does not itself complete a task.
    # A different last page is needed at each task.
    both = frozenset([0, 1])

    def rules(paid):
        accepted = {x for x in both if x+1 in paid}
        moves = [(1, [(both, paid | {p})]) for p in {0, 1, 2} - paid]
        if 0 in paid:
            moves.append((1, [({x}, paid) for x in both]))
        return accepted, moves

    # Raise the terminal page prices to three.
    def priced(paid):
        ok, moves = rules(paid)
        return ok, [(3 if (branch[0][1] - paid) & {1, 2} else c, branch)
                    for c, branch in moves]

    assert not wins(both, set(), 4, priced) and wins(both, set(), 5, priced)
    print("6400 policy checks and a 6 to 5 unlock")


def sharp(vertices, edges, alphabet):
    required = {i for i in vertices if alphabet == 2 or
                sum(i in e for e in edges) == 1}
    cover = next(c for c in subsets(edges) if required <= set().union(*c))
    # Tasks are (unique failed edge, endpoints seeing zero).
    tasks = [(e, set(e)) for e in cover]
    tasks += [(e, {i}) for e in edges-cover for i in e]

    def success(omit):
        for i in vertices:
            neighbors = [e for e in edges if i in e]
            blocked = [set() for _ in range(alphabet)]
            for x, (e, zero) in enumerate(tasks):
                if x == omit or i not in e:
                    continue
                r = 0 if i in zero else 1+neighbors.index(e) % (alphabet-1)
                blocked[r].add(e)
            if all(len(group) < len(neighbors) for group in blocked):
                return True
        return False

    assert not success(None)
    assert all(success(x) for x in range(len(tasks)))
    return len(tasks)


def graphs():
    count = 0
    for n in range(2, 6):
        v = set(range(n))
        for edges in subsets(combinations(v, 2)):
            if set().union(*edges) != v:
                continue
            for q in (2, 3):
                sharp(v, edges, q)
                count += 1
    print(count, "sharp constructions")
    for n in range(2, 9):
        v = set(range(n))
        full = frozenset(combinations(v, 2))
        print(n, len(full), *(sharp(v, full, q) for q in (2, 3)))


if __name__ == "__main__":
    games()
    graphs()
