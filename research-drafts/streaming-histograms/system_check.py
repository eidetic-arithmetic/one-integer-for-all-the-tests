"""Independent finite game, a small winning family and message replay."""

from functools import cache
from itertools import combinations, permutations, product
from random import Random

from systems import Code, Result, simplex, solve


def direct(increments, labels, states, depth):
    """Split actual successive sums. No templates, joins or translations."""
    @cache
    def possible(positions, t):
        if not t:
            return True
        children = frozenset(
            tuple(a+b for a, b in zip(p, step))
            for p in positions for step in increments
        )
        return split(children, t-1, labels)

    @cache
    def split(points, t, left):
        if not points:
            return True
        if len(points) > left*states:
            return False
        if left == 1:
            return possible(points, t)
        x = min(points)
        lo = max(0, len(points)-(left-1)*states-1)
        for r in range(lo, min(states, len(points))):
            for choice in combinations(points-{x}, r):
                part = frozenset(choice) | {x}
                if possible(part, t) and split(points-part, t, left-1):
                    return True
        return False

    zero = (0,)*len(increments[0])
    out = possible(frozenset((zero,)), depth)
    possible.cache_clear()
    split.cache_clear()
    return out


def ternary():
    # An independent small certificate for three inputs and binary messages.
    steps = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    a = ((0, 0, 2), (0, 1, 1), (1, 0, 1), (1, 1, 0))
    b = ((0, 0, 2), (0, 1, 1), (0, 2, 0), (1, 0, 1))

    def move(part, p, i):
        return {tuple(y[v]+int(u == i) for u, v in enumerate(p)) for y in part}

    def expand(part):
        return set.union(*(move(part, (0, 1, 2), i) for i in range(3)))

    assert expand(a) == move(b, (0, 1, 2), 2) | move(a, (0, 2, 1), 0)
    assert expand(b) == move(a, (0, 2, 1), 1) | move(b, (1, 0, 2), 2)
    family = {tuple(sorted(tuple(x[i] for i in p) for x in part))
              for part in (a, b) for p in permutations(range(3))}
    return Result(steps, 2, 4, (), tuple((t,) for t in sorted(family)))


def transfers(result):
    """Check the reported sum identity at every compiled transition."""
    code = Code(result)
    count = 0
    for i, t in enumerate(result.family):
        for scale in (0, 31):
            # Allow placements with overlap and with independent anchors.
            anchors = tuple(tuple(scale*(j-u) for j in range(len(code.zero)))
                            for u in range(len(t)))
            public = i, anchors
            for s in range(sum(map(len, t))):
                start = code.total(public, s)
                for step in result.steps:
                    bit, h = code.send(public, s, step)
                    assert 0 <= bit < result.labels and 0 <= h < result.states
                    end = code.total(code.update(public, bit), h)
                    assert end == tuple(x+y for x, y in zip(start, step))
                    count += 1
    return count


def replay(result, length, rng):
    code = Code(result)
    n = 0
    for word in [*product(result.steps, repeat=length), rng.choices(result.steps, k=30000)]:
        public, state = code.start(), 0
        sent = []
        total = [0]*len(code.zero)
        for step in word:
            label, state = code.send(public, state, step)
            sent.append(label)
            public = code.update(public, label)
            for i, v in enumerate(step):
                total[i] += v
            assert code.total(public, state) == tuple(total)
            n += 1
        # Decode again from only the public labels and the final state.
        reader = code.start()
        for label in sent:
            reader = code.update(reader, label)
        assert code.total(reader, state) == tuple(total)
    return n


def check():
    examples = [
        (simplex(3), 2, 1, 1), (simplex(3), 2, 2, 2),
        (simplex(3), 2, 3, 4), (simplex(3), 2, 4, None),
        (simplex(4), 2, 3, 2), (simplex(4), 2, 4, 3),
        (simplex(4), 3, 2, 2), (simplex(4), 3, 3, None),
        (simplex(5), 4, 2, 2), (simplex(5), 4, 3, None),
        (simplex(2), 2, 1, None), (simplex(2), 1, 3, 3),
    ]
    for d in range(3, 6):
        for k in range(2, d):
            s = (d-2)//(k-1)+1
            steps = tuple((x,) for x in range(d))
            examples.append((steps, k, s, None))
    checks = count = 0
    for a, k, s, expected in examples:
        result = solve(a, k, s)
        print("marks, labels, states, rounds", len(a), k, s, result.rounds, flush=True)
        assert result.obstruction == expected
        for t in range(1, 5):
            assert direct(a, k, s, t) == (expected is None or t < expected)
            checks += 1
        if result.family:
            count += transfers(result)
    print("independent short games", checks)
    small = ternary()
    count += transfers(small)
    print("transition checks", count)
    rng = Random(9061)
    runs = [small, solve(simplex(3), 2, 4), solve(((0,), (1,), (2,)), 2, 2)]
    print("prefixes including long walks", sum(replay(r, 8, rng) for r in runs))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    check()
