"""Exact finite-horizon delayed histogram trees, with independent tiny oracles."""

from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb, log


def add(left, right):
    return tuple(a+b for a, b in zip(left, right, strict=True))


@cache
def layer(dimension, degree):
    if dimension == 1:
        return ((degree,),)
    return tuple((first, *tail) for first in range(degree, -1, -1)
                 for tail in layer(dimension-1, degree-first))


@cache
def shadow(points, steps):
    return frozenset(add(point, shift) for point in points for shift in layer(len(next(iter(points))), steps))


def split(points, alphabet):
    """Unlabeled partitions into no more than alphabet classes."""
    ordered = sorted(points)
    blocks = []

    def visit(index):
        if index == len(ordered):
            yield tuple(frozenset(block) for block in blocks)
            return
        for block in blocks:
            block.append(ordered[index])
            yield from visit(index+1)
            block.pop()
        if len(blocks) < alphabet:
            blocks.append([ordered[index]])
            yield from visit(index+1)
            blocks.pop()

    yield from visit(0)


def tree_with_cap(dimension, alphabet, horizon, delay, cap):
    """Pareto profiles record charges owed to virtual ancestors."""
    last = max(0, horizon-delay)
    root = frozenset({(0,)*dimension})
    if horizon <= delay and delay:
        return {(): root} if len(shadow(root, horizon)) <= cap else None
    if delay == 0:
        @cache
        def ordinary(level, points):
            if len(points) > cap:
                return None
            if level == last:
                return ()
            expanded = shadow(points, 1)
            if len(expanded) > cap*alphabet:
                return None
            for parts in split(expanded, alphabet):
                subtrees = tuple(ordinary(level+1, group) for group in parts)
                if all(subtree is not None for subtree in subtrees):
                    return tuple(zip(parts, subtrees, strict=True))
            return None

        answer = ordinary(0, root)
    else:
        @cache
        def profiles(level, points):
            first = max(0, level-delay+1)
            terminal_levels = tuple(min(i+delay-1, last) for i in range(first, level+1))
            static = []
            for i, endpoint in enumerate(terminal_levels, start=first):
                minimum = len(shadow(points, i+delay-level))
                if minimum > cap:
                    return ()
                static.append(minimum if endpoint == level else None)
            if level == last:
                return ((tuple(static[:-1]), ()),)

            profile_to_tree = {}
            for parts in split(shadow(points, 1), alphabet):
                options = tuple(profiles(level+1, group) for group in parts)
                if any(not choices for choices in options):
                    continue
                for selected in product(*options):
                    masses = tuple(
                        value if value is not None else
                        sum(item[0][i-max(0, level-delay+2)] for item in selected)
                        for i, value in enumerate(static, start=first)
                    )
                    if max(masses) > cap:
                        continue
                    charge = masses[:-1]
                    if any(all(x <= y for x, y in zip(earlier, charge, strict=True))
                           for earlier in profile_to_tree):
                        continue
                    profile_to_tree = {
                        earlier: tree for earlier, tree in profile_to_tree.items()
                        if not all(x <= y for x, y in zip(charge, earlier, strict=True))
                    }
                    profile_to_tree[charge] = tuple(
                        (group, chosen[1]) for group, chosen in zip(parts, selected, strict=True)
                    )
                    if not charge:
                        return tuple(profile_to_tree.items())
            return tuple(profile_to_tree.items())

        answer = profiles(0, root)
        answer = answer[0][1] if answer else None

    if answer is None:
        return None
    tree = {(): root}

    def unfold(branches, prefix):
        for label, (points, children) in enumerate(branches):
            node = (*prefix, label)
            tree[node] = points
            unfold(children, node)

    unfold(answer, ())
    return tree


def minimum_width(dimension, alphabet, horizon, delay):
    minimal = min(delay, horizon)
    for bound in range(max(1, comb(minimal+dimension-1, dimension-1)), len(layer(dimension, horizon))+1):
        tree = tree_with_cap(dimension, alphabet, horizon, delay, bound)
        if tree is not None:
            return bound, tree
    raise AssertionError("The all-dummy program should be feasible.")


def elements(dimension):
    return tuple(tuple(int(i == j) for i in range(dimension)) for j in range(dimension))


def finite_slot_sets(tree, horizon, delay):
    last = max(0, horizon-delay)
    results = []
    for t in range(1, horizon+1):
        public_length = max(0, t-delay)
        virtual_length = min(t-1 if delay else t, last)
        grouped = defaultdict(set)
        for virtual, points in tree.items():
            if len(virtual) == virtual_length:
                prefix = virtual[:public_length]
                pending = virtual[public_length:]
                grouped[prefix].update((pending, y) for y in shadow(points, t-virtual_length))
        results.append(grouped)
    return results


def compile_and_check(dimension, alphabet, horizon, delay, width, tree):
    """Check every prefix using only the public prefix and the queued pair."""
    last = max(0, horizon-delay)
    unit = elements(dimension)
    slots = finite_slot_sets(tree, horizon, delay)
    visited = 0
    for public_sets in slots:
        assert max(map(len, public_sets.values())) <= width

    def choose(prefix, counts):
        return next((label for label in range(alphabet)
                     if counts in tree.get((*prefix, label), ())), None)

    def visit(t, public, pending, count, true_count):
        nonlocal visited
        assert count == true_count
        if t:
            assert (pending, count) in slots[t-1][public]
        visited += 1
        if t == horizon:
            return
        for mark in range(dimension):
            observed = add(count, unit[mark])
            if not delay:
                output = choose(public, observed)
                assert output is not None
                visit(t+1, (*public, output), (), observed, add(true_count, unit[mark]))
                continue
            queue = pending
            if 1 <= t <= last:
                chosen = choose(public + pending, count)
                assert chosen is not None
                queue = (*queue, chosen)
            if t+1 > delay:
                output, *tail = queue
                visit(t+1, (*public, output), tuple(tail), observed, add(true_count, unit[mark]))
            else:
                visit(t+1, public, queue, observed, add(true_count, unit[mark]))

    zero = (0,)*dimension
    visit(0, (), (), zero, zero)
    return visited


def histogram(history, dimension):
    return tuple(history.count(symbol) for symbol in range(dimension))


def exhaustive_causal(dimension, alphabet, horizon, delay):
    """Independent brute force on all label assignments to input histories."""
    last = max(0, horizon-delay)
    histories = [tuple(product(range(dimension), repeat=t)) for t in range(horizon+1)]
    virtual_inputs = tuple(history for t in range(1, last+1) for history in histories[t])
    best = len(layer(dimension, horizon))
    count = 0
    for labels in product(range(alphabet), repeat=len(virtual_inputs)):
        assignments = dict(zip(virtual_inputs, labels, strict=True))
        cost = 1
        for t in range(1, horizon+1):
            number_released = max(0, t-delay)
            number_decided = min(t-1 if delay else t, last)
            blocks = defaultdict(set)
            for history in histories[t]:
                virtual = tuple(assignments[history[:i]] for i in range(1, number_decided+1))
                blocks[virtual[:number_released]].add((virtual[number_released:], histogram(history, dimension)))
            cost = max(cost, max(map(len, blocks.values())))
            if cost >= best:
                break
        best = min(best, cost)
        count += 1
    return best, count


def shadow_lower(dimension, horizon, delay, ordinary_width):
    """A lexicographic r-fold shadow in degree horizon-delay."""
    degree = max(0, horizon-delay)
    if delay > horizon:
        return len(layer(dimension, horizon))
    lex = frozenset(layer(dimension, degree)[:ordinary_width])
    return len(shadow(lex, delay))


def noisy_suffix(history, marks, at_time, delay):
    """The correct delayed bit 0 can flip upwards, using current-mark probabilities."""
    full = (*history, *marks)
    ideal = tuple(full[i-delay-1] if i > delay else 0
                  for i in range(at_time+1, at_time+len(marks)+1))
    for reply in product((0, 1), repeat=len(marks)):
        weight = Fraction(1)
        for i, (actual, wanted) in enumerate(zip(reply, ideal, strict=True)):
            if actual < wanted:
                weight = 0
                break
            if wanted == 0:
                no_flip = Fraction(1, 3) if marks[i] else Fraction(2, 3)
                weight *= no_flip if actual == 0 else 1-no_flip
        if weight:
            yield reply, weight


def quantum_triangle_control():
    # The marks themselves are the virtual labels, with noisy upward flips.
    # Positive probabilities may depend on current marks, but support does not.
    at_time, delay, horizon = 5, 3, 7
    suffix = (0,) * min(delay-1, horizon-at_time)
    inputs = tuple(product((0, 1), repeat=at_time))
    public = (0, 1)
    candidates = {}
    for history in inputs:
        if history[:at_time-delay] != public:
            continue
        outcomes = dict(noisy_suffix(history, suffix, at_time, delay))
        pending = min(outcomes)
        assert pending == history[at_time-delay:at_time-delay+len(suffix)]
        pair = (sum(history), pending)
        candidates.setdefault(pair, outcomes)
    ordered = sorted(candidates)
    readings = [
        tuple(candidates[later].get(pending, 0) if total == later[0] else 0 for later in ordered)
        for total, pending in ordered
    ]
    for i, row in enumerate(readings):
        assert row[i] > 0 and all(value == 0 for value in row[i+1:])
    # A nonorthogonal PSD realization of the same triangular zero pattern:
    # states are vv^T and effects are standard coordinate projectors.
    vectors = [
        tuple(0 if i < j else (1 if readings[i][j] else 0) for i in range(len(ordered)))
        for j in range(len(ordered))
    ]
    assert all(vectors[j][j] for j in range(len(ordered)))
    assert any(sum(x*y for x, y in zip(vectors[j], vectors[k], strict=True))
               for j in range(len(ordered)) for k in range(j))
    print(f"Noisy delayed support: triangular future-disclosure test on {len(ordered)} pairs")


def rate_checks():
    def qstar(k, rho):
        if rho <= k*log(k)/(k-1)**2:
            return float(k)
        low, high = 1., float(k)
        for _ in range(80):
            q = (low+high)/2
            if q*log(q)/(q-1)**2 > rho:
                low = q
            else:
                high = q
        return (low+high)/2

    for k in (2, 3, 5):
        transition = k*log(k)/(k-1)**2
        assert qstar(k, transition/2) == qstar(k, transition) == k
        middle = qstar(k, 2*transition)
        assert 1 < middle < k
        rho = 1e5
        q = qstar(k, rho)
        assert abs(rho*(q-1)-1) < 1e-4
        rate = q*log(q)/(q-1)-log(q-1)+rho*log(q)
        assert abs(rate-log(rho)-2) < 1e-4
    print("Delay rate: phase transitions and large-rho constant 2 checked at K=2,3,5")


if __name__ == "__main__":
    tiny_cases = tuple((2, 2, n, r) for n in range(1, 5) for r in range(n+2) if n-r <= 3)
    tiny_cases += ((3, 2, 2, 0), (3, 2, 3, 1), (3, 2, 4, 2), (3, 3, 3, 2))
    cases = (*tiny_cases, *((2, 2, 6, r) for r in range(7)),
             *((3, 2, 5, r) for r in range(1, 6)))
    choices = visits = 0
    results = {}
    for d, k, n, r in cases:
        width, tree = minimum_width(d, k, n, r)
        ordinary = minimum_width(d, k, max(0, n-r), 0)[0]
        assert width >= shadow_lower(d, n, r, ordinary)
        visits += compile_and_check(d, k, n, r, width, tree)
        results[d, k, n, r] = width
        if (d, k, n, r) in tiny_cases:
            direct, enumerated = exhaustive_causal(d, k, n, r)
            assert direct == width
            choices += enumerated
    print(f"{len(cases)} finite optima, {choices} direct causal trees, {visits} compiled prefixes")
    print(f"d=2, K=2, N=6: {[results[2,2,6,r] for r in range(7)]}")
    print(f"d=3, K=2, N=5: {[results[3,2,5,r] for r in range(1,6)]}")
    quantum_triangle_control()
    rate_checks()
