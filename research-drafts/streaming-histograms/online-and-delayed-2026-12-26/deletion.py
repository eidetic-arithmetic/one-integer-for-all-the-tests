"""Exact small deletion games, with independent full-prefix and terminal checks."""

from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, perm


def changed(profile, coordinate, delta):
    return profile[:coordinate] + (profile[coordinate] + delta,) + profile[coordinate + 1:]


def histograms(d, n):
    return tuple(sorted({tuple(word.count(i) for i in range(d))
                         for word in combinations_with_replacement(range(d), n)}))


def assignments(states, d):
    def options(updated):
        return [(letter, changed(updated, letter, -1))
                for letter, count in enumerate(updated) if count]

    for choices in product(*(options(updated) for updated in states)):
        buckets = [[] for _ in range(d)]
        for letter, residual in choices:
            buckets[letter].append(residual)
        yield choices, buckets


def make_solver(d, terminal="histogram", full_prefix=False):
    """Return the optimum and one policy for every small input subproblem.

    'output' waives disclosure of the residual at the endpoint. For the
    full-prefix oracle, equal residuals still count as independent histories
    before optimizing an assignment.
    """
    @cache
    def optimize(states, r):
        if not states:
            return 0, {}
        if not r:
            return (len(set(states)) if terminal == "histogram" else 1), {}
        expanded = sorted(changed(state, arrival, 1)
                          for state in states for arrival in range(d))
        if not full_prefix:
            expanded = sorted(set(expanded))
        if r == 1 and terminal == "histogram":
            return len(set(expanded)), {v: next(i for i, c in enumerate(v) if c) for v in expanded}
        best, policy = float("inf"), None
        for choices, buckets in assignments(expanded, d):
            unique = sorted if full_prefix else lambda x: sorted(set(x))
            cost = sum(optimize(tuple(unique(bucket)), r - 1)[0] for bucket in buckets)
            if cost < best:
                best, policy = cost, dict(zip(expanded, (letter for letter, _ in choices)))
        return best, policy

    return optimize


def count_empty(d, t, n, solver, full_prefix=False, terminal="histogram"):
    if n <= t:
        return len(histograms(d, n)) if terminal == "histogram" else 1
    profiles = histograms(d, t)
    if full_prefix:
        profiles = sorted(tuple(word.count(i) for i in range(d))
                          for word in product(range(d), repeat=t))
    return solver(tuple(profiles), n - t)[0]


def play(d, t, n, solver, initial=None):
    """Execute one optimal policy on every input word at this horizon."""
    observations = list(product(range(d), repeat=n))
    endpoints = set()
    root = (initial,) if initial is not None else histograms(d, min(t, n))
    initial_length = 0 if initial is not None else min(t, n)
    for word in observations:
        release = ()
        state = initial if initial is not None else tuple(word[:initial_length].count(i) for i in range(d))
        family = root
        for j in range(initial_length, n):
            _, policy = solver(family, n - j)
            updated = changed(state, word[j], 1)
            choice = policy[updated]
            assert updated[choice] > 0
            state = changed(updated, choice, -1)
            family = tuple(sorted({changed(x, choice, -1) for x, i in policy.items() if i == choice}))
            assert state in family
            release += (choice,)
        base = initial if initial is not None else (0,) * d
        assert tuple(state[i] + release.count(i) for i in range(d)) == tuple(
            base[i] + word.count(i) for i in range(d))
        endpoints.add((release, state))
    return endpoints


def new_with_fixed_initial(d, t, n, initial, solver):
    """Convert the initialized game to the empty-start game via a causal queue."""
    original = play(d, t, n, solver, initial)
    expected = set()
    for output, final in original:
        old = list(initial)
        new = []
        for letter in output:
            if old[letter]:
                old[letter] -= 1
            else:
                new.append(letter)
        retained_output = tuple(new[:max(0, n - t)])
        residual = tuple(final[i] + output.count(i) - initial[i] - retained_output.count(i)
                         for i in range(d))
        expected.add((retained_output, residual))
    actual = set()
    for word in product(range(d), repeat=n):
        old = list(initial)
        queue = []
        output = ()
        current = initial
        family = (initial,)
        for j, arrival in enumerate(word, 1):
            _, policy = solver(family, n - j + 1)
            updated = changed(current, arrival, 1)
            letter = policy[updated]
            current = changed(updated, letter, -1)
            family = tuple(sorted({changed(x, letter, -1) for x, i in policy.items() if i == letter}))
            if old[letter]:
                old[letter] -= 1
            else:
                queue.append(letter)
            if j > t:
                assert queue
                output += (queue.pop(0),)
        residual = tuple(word.count(i) - output.count(i) for i in range(d))
        actual.add((output, residual))
    assert actual == expected and len(actual) <= len(original)
    return len(actual)


def check_unrestricted():
    total = 0
    for d, t, horizon in ((2, 1, 7), (2, 2, 6), (2, 3, 6), (3, 1, 6), (3, 2, 5), (4, 1, 5)):
        solver = make_solver(d)
        f = [count_empty(d, t, n, solver) for n in range(horizon + 1)]
        for n, optimum in enumerate(f):
            assert optimum * (t + 1)**n >= d**n
            assert len(play(d, t, n, solver)) == optimum
            for m in range(t, horizon + 1 - n):
                assert f[m] * f[n] <= comb(n + t, t) * f[m + n]
                assert f[m + n] <= f[m] * f[n]
            if n <= 4:
                for initial in histograms(d, t):
                    assert solver((initial,), n)[0] == optimum
                    assert new_with_fixed_initial(d, t, n, initial, solver) == optimum
            if n <= 3:
                profiles = histograms(d, t)
                for bits in product((False, True), repeat=len(profiles)):
                    family = tuple(h for h, keep in zip(profiles, bits) if keep)
                    g = solver(family, n)[0]
                    assert g * comb(n + t, t) >= len(family) * optimum
                    assert g <= len(family) * optimum
            total += d**n
        print(f"d={d}, t={t}: exact endpoints {f}.")
    print(f"Replayed {total} ordinary words, plus initialized games with causal queue conversion.")


def check_full_prefix():
    checks = 0
    for d, t, horizon in ((2, 1, 4), (2, 2, 4), (3, 1, 3)):
        for endpoint in ("histogram", "output"):
            grouped = make_solver(d, endpoint)
            oracle = make_solver(d, endpoint, full_prefix=True)
            for n in range(horizon + 1):
                true = count_empty(d, t, n, grouped, terminal=endpoint)
                assert true == count_empty(d, t, n, oracle, full_prefix=True, terminal=endpoint)
                checks += 1
    grouped = make_solver(2)
    waived = make_solver(2, "output")
    assert count_empty(2, 1, 2, grouped) == 3
    assert count_empty(2, 1, 2, waived, terminal="output") == 2
    print(f"Independent full-prefix oracle agrees on {checks} cases with both terminal conventions.")


def distinct_optimum(d, n, t):
    @cache
    def game(used, states, remaining):
        if not remaining:
            return len(states)
        expanded = sorted({held | (1 << i) for held in states
                           for i in range(d) if not (used | held) & (1 << i)})
        if remaining == 1:
            return len(expanded)
        options = [[(i, held ^ (1 << i)) for i in range(d) if held & (1 << i)]
                   for held in expanded]
        best = float("inf")
        for choices in product(*options):
            children = {}
            for released, kept in choices:
                children.setdefault(released, set()).add(kept)
            cost = sum(game(used | (1 << i), tuple(sorted(child)), remaining - 1)
                       for i, child in children.items())
            best = min(best, cost)
        return best

    initial = tuple(sorted(sum(1 << i for i in subset) for subset in combinations(range(d), min(t, n))))
    if n <= t:
        return len(initial)
    return game(0, initial, n - t)


def check_distinct():
    for t in (1, 2):
        for n in range(2, 5):
            previous = None
            for d in range(n, min(n + 3, 6 if t == 1 else 5)):
                g = distinct_optimum(d, n, t)
                f = count_empty(d, t, n, make_solver(d))
                assert g <= f <= g + d**n - perm(d, n)
                if previous:
                    last_g, last_d = previous
                    assert last_g * perm(d, n) <= g * perm(last_d, n)
                previous = g, d
    print("Distinct-symbol extension, restriction, and normalized endpoint inequalities passed.")


def check_extra_buffer():
    for d, t in ((2, 1), (2, 2), (3, 1)):
        first, second = make_solver(d), make_solver(d)
        for n in range(t + 1, 5):
            endpoints = play(d, t, n, first)
            delayed = {(word[:-1], changed(hist, word[-1], 1)) for word, hist in endpoints}
            assert count_empty(d, t + 1, n, second) <= len(delayed) <= len(endpoints)
    print("One-extra-token endpoint projection verified on short games.")


if __name__ == "__main__":
    check_unrestricted()
    check_full_prefix()
    check_distinct()
    check_extra_buffer()
