"""Online additive statistics with a public transcript and bounded private state.

An increment is an integer tuple. A template is a tuple of finite sets of
points ("parts"). Each part may be translated independently. Containment
allows omitting points, merging images and unused parts. A singleton part
does not have to touch any of the others. See before-the-question.tex.

Small inputs only. Lists of covers and maximal templates can be large.
"""

from dataclasses import dataclass
from functools import cache
from itertools import combinations, combinations_with_replacement


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def normalize(points):
    """Remove a translation and coalesce equal points within one part."""
    lower = tuple(map(min, zip(*points)))
    return tuple(sorted({sub(x, lower) for x in points}))


def size(template):
    return sum(map(len, template))


def indexed(template):
    return tuple((i, x) for i, part in enumerate(template) for x in part)


def join(template, i, j, v):
    """Translate part j by v in the coordinates of part i and merge them."""
    rest = [a for h, a in enumerate(template) if h not in (i, j)]
    merged = template[i] + tuple(add(v, x) for x in template[j])
    return tuple(sorted([*rest, normalize(merged)]))


def placements(target, stock):
    """Cover target with stock, respecting the independent target parts.

    Each stock part can translate into ONE target part. Return (part, offset)
    per stock part, or None in a slot for a part not used. Failure of the
    whole test returns None instead of a tuple.
    """
    if size(target) > size(stock):
        return None
    pts = indexed(target)
    bits = {p: 1 << i for i, p in enumerate(pts)}

    @cache
    def shifts(part, k):
        i, x = pts[k]
        options = {}
        for p in part:
            v = sub(x, p)
            mask = sum(bits.get((i, add(y, v)), 0) for y in part)
            options[mask] = (i, v)
        return options

    @cache
    def search(mask, left):
        if not mask:
            return (None,)*len(stock)
        if mask.bit_count() > sum(len(stock[j]) for j in left):
            return None
        k = (mask & -mask).bit_length()-1
        tried = set()
        for j in left:
            part = stock[j]
            if part in tried:
                continue
            tried.add(part)
            for hit, where in shifts(part, k).items():
                tail = search(mask & ~hit, tuple(t for t in left if t != j))
                if tail is not None:
                    return tail[:j]+(where,)+tail[j+1:]
        return None

    res = search((1 << len(pts))-1, tuple(range(len(stock))))
    search.cache_clear()
    shifts.cache_clear()
    return res


def expand(template, steps):
    return tuple(tuple(sorted({add(x, a) for x in part for a in steps}))
                 for part in template)


def stocks(family, labels):
    """One independently chosen next template for each public label."""
    for choices in combinations_with_replacement(range(len(family)), labels):
        yield choices, tuple(g for j in choices for g in family[j])


def reduce_family(good):
    """Retain only maximal templates under coverage."""
    roots = []
    for t in sorted(good, key=lambda q: (-size(q), -len(q), q)):
        if any(placements(t, r) is not None for r in roots):
            continue
        roots = [r for r in roots if placements(r, t) is None]
        roots.append(t)
    return tuple(sorted(roots))


def predecessor(family, steps, labels, states, reserve=0):
    """Construct all one-step predecessors by forcing only necessary joins."""
    zero = sub(steps[0], steps[0])
    todo = [((zero,),)*states]
    seen, good = set(), set()
    differences = {zero}
    for t in family:
        for part in t:
            differences.update(sub(x, y) for x in part for y in part)
    choices = {tuple(sorted(stock)) for _, stock in stocks(family, labels)}
    choices = sorted(choices, key=lambda q: (-size(q), q))
    # At each ordinary prefix leave a distinct (label, state) pair
    # available for each possible first rare type.
    capacity = min(max(map(size, choices), default=0), labels*states-reserve)
    while todo:
        t = todo.pop()
        if t in seen:
            continue
        seen.add(t)
        g = expand(t, steps)
        if size(g) <= capacity and any(placements(g, stock) is not None for stock in choices):
            good.add(t)
            continue
        # Otherwise any successful specialization has two different parts
        # reaching points in one stock part. If over capacity there must
        # already be a coincidence. Enumerate the necessary equalities.
        offsets = {zero} if size(g) > capacity else differences
        for i, j in combinations(range(len(t)), 2):
            shifts = {add(sub(x, y), d) for x in g[i] for y in g[j] for d in offsets}
            for v in shifts:
                u = join(t, i, j, v)
                if u not in seen:
                    todo.append(u)
    return reduce_family(good), len(seen)


def simplex(d):
    """Unrestricted iid law on d letters. Omit the last count."""
    if d < 2:
        raise ValueError("need at least two letters")
    return tuple(tuple(int(i == j) for j in range(d-1)) for i in range(d))


@dataclass(frozen=True)
class Result:
    steps: tuple
    labels: int
    states: int
    rounds: tuple               # (predecessors tested, maximal ones kept)
    family: tuple               # empty iff there was a finite obstruction
    reserve: int = 0            # first-hit classes

    @property
    def obstruction(self):
        return None if self.family else len(self.rounds)


def solve(steps, labels, states, reserve=0):
    """Stop at the first obstruction, or return an indefinitely reusable family.

    reserve gives the number of distinguishable first rare types. Use
    FirstHit instead of Code to transmit both kinds of observations.
    """
    steps = tuple(sorted(set(steps)))
    if not isinstance(reserve, int) or reserve < 0:
        raise ValueError("the number of reserved slots must be a nonnegative integer")
    if not steps or labels <= 0 or states <= 0:
        raise ValueError("nonempty input and positive label/state counts required")
    if not steps[0] or any(len(v) != len(steps[0]) for v in steps):
        raise ValueError("use tuples of one common positive dimension")
    if not all(isinstance(u, int) for v in steps for u in v):
        raise ValueError("need integer increments")
    family = (((sub(steps[0], steps[0]),),)*states,)
    rounds = []
    while True:
        new, count = predecessor(family, steps, labels, states, reserve)
        rounds.append((count, len(new)))
        if not new or new == family:
            return Result(steps, labels, states, tuple(rounds), new, reserve)
        family = new


class Code:
    """Compile a closed family into public updates and private transitions.

    The only private variable is an integer in range(states). Call start()
    at both ends. At each mark the sender uses send(), and both ends call
    update() with its first output. When the private state is disclosed,
    total() reads the exact sum. No step log is needed.
    """

    def __init__(self, result):
        if not result.family:
            raise ValueError("no winning family")
        self.family = result.family
        self.labels = result.labels
        self.zero = sub(result.steps[0], result.steps[0])
        self.points = tuple(map(indexed, self.family))
        self.branches, self.moves = {}, {}
        for i, t in enumerate(self.family):
            if not t or not all(t) or size(t) > result.states:
                raise ValueError("invalid template")
            for chosen, stock in stocks(self.family, self.labels):
                placed = placements(expand(t, result.steps), stock)
                if placed is not None:
                    break
            else:
                raise ValueError("family is not closed")
            assignment, start = {}, 0
            for label, j in enumerate(chosen):
                end = start + len(self.family[j])
                mapping = placed[start:end]
                self.branches[i, label] = j, mapping
                for private, (part, x) in enumerate(self.points[j]):
                    where = mapping[part]
                    if where is not None:
                        h, v = where
                        assignment[h, add(x, v)] = label, private
                start = end
            for private, (h, x) in enumerate(self.points[i]):
                for a in result.steps:
                    self.moves[i, private, a] = assignment[h, add(x, a)]

    def start(self):
        """Return initial public data. Initial private state is always zero."""
        first = sub(self.zero, self.points[0][0][1])
        return 0, (first,) + (self.zero,)*(len(self.family[0])-1)

    def send(self, public, private, step):
        """Return the public label and the new private state."""
        return self.moves[public[0], private, step]

    def update(self, public, label):
        i, anchors = public
        j, mapping = self.branches[i, label]
        return j, tuple(self.zero if p is None else add(anchors[p[0]], p[1])
                        for p in mapping)

    def total(self, public, private):
        i, anchors = public
        part, v = self.points[i][private]
        return add(anchors[part], v)


class FirstHit:
    """Combine a running sum and a priority rule for the first rare mark.

    Pass an ordinary increment tuple or a rare integer in range(reserve).
    A rare value overrides the sum and persists to the end of the block.
    The public data remember the previous template and label, so the
    private state is still just one index. Start the private state at zero.
    """

    def __init__(self, result):
        self.code = Code(result)
        self.rare = {}
        self.meaning = {}
        for i, positions in enumerate(self.code.points):
            used = {self.code.moves[i, j, a] for j in range(len(positions))
                    for a in result.steps}
            unused = [(b, j) for b in range(result.labels)
                      for j in range(result.states) if (b, j) not in used]
            if len(unused) < result.reserve:
                raise ValueError("insufficient slots for the rare classes")
            for r, (b, j) in enumerate(unused[:result.reserve]):
                self.rare[i, r] = b, j
                self.meaning[i, b, j] = r

    def start(self):
        return self.code.start(), None, None

    def send(self, public, private, mark):
        current, previous, label = public
        r = self.meaning.get((previous, label, private), mark)
        if isinstance(r, int):
            return self.rare[current[0], r]
        return self.code.send(current, private, r)

    def update(self, public, label):
        current = public[0]
        return self.code.update(current, label), current[0], label

    def total(self, public, private):
        current, previous, label = public
        r = self.meaning.get((previous, label, private))
        return self.code.total(current, private) if r is None else r
