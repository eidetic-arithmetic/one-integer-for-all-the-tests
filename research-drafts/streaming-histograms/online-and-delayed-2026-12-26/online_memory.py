"""Exact finite checks for the simplex-cover histogram protocol."""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from itertools import combinations, islice, product
from math import comb

Histogram = tuple[int, ...]


def simplex(degree: int, dimension: int):
    """Generate weak compositions in decreasing lexicographic order."""
    if dimension == 1:
        yield (degree,)
    else:
        for first in range(degree, -1, -1):
            for tail in simplex(degree - first, dimension - 1):
                yield (first, *tail)


def size(degree: int, dimension: int) -> int:
    return comb(degree + dimension - 1, dimension - 1)


def add(left: Histogram, right: Histogram) -> Histogram:
    return tuple(a + b for a, b in zip(left, right, strict=True))


def subtract(left: Histogram, right: Histogram) -> Histogram:
    return tuple(a - b for a, b in zip(left, right, strict=True))


def dominates(target: Histogram, shift: Histogram) -> bool:
    return all(a >= b for a, b in zip(target, shift, strict=True))


def verify_cover(dimension: int, reserve: int, block: int, alphabet: int,
                 shifts: tuple[Histogram, ...]) -> dict[Histogram, int]:
    """Return the first covering name for each target or reject the cover."""
    if min(dimension, block, alphabet) < 1 or reserve < 0:
        raise ValueError("Invalid dimensions, block, alphabet, or reserve")
    if len(set(shifts)) != len(shifts) or not 1 <= len(shifts) <= alphabet**block:
        raise ValueError("Shift names must be distinct and fit in one block")
    for shift in shifts:
        if len(shift) != dimension or sum(shift) != block or min(shift) < 0:
            raise ValueError(f"Invalid shift {shift}")
    names = {}
    for target in simplex(reserve + block, dimension):
        for index, shift in enumerate(shifts):
            if dominates(target, shift):
                names[target] = index
                break
        else:
            raise ValueError(f"Uncovered target {target}")
    return names


def cover_masks(dimension: int, reserve: int, block: int):
    shifts = tuple(simplex(block, dimension))
    targets = tuple(simplex(reserve + block, dimension))
    index = {target: position for position, target in enumerate(targets)}
    masks = []
    for shift in shifts:
        mask = 0
        for residual in simplex(reserve, dimension):
            mask |= 1 << index[add(shift, residual)]
        masks.append(mask)
    return shifts, targets, tuple(masks)


def greedy_cover(dimension: int, reserve: int, block: int):
    shifts, targets, masks = cover_masks(dimension, reserve, block)
    uncovered = (1 << len(targets)) - 1
    names = []
    while uncovered:
        best = max(range(len(masks)), key=lambda index: (uncovered & masks[index]).bit_count())
        names.append(shifts[best])
        uncovered &= ~masks[best]
    return tuple(names)


def type_greedy_cover(dimension: int, reserve: int, block: int):
    """Greedy cover using coordinate types and inclusion-exclusion on translates."""
    degree = reserve + block
    candidates = tuple(simplex(block, dimension))
    complement = {(0,) * dimension: 1}
    chosen = []

    def join(left, right):
        return tuple(max(a, b) for a, b in zip(left, right, strict=True))

    def number_of_multiples(divisor):
        remainder = degree - sum(divisor)
        return size(remainder, dimension) if remainder >= 0 else 0

    def uncovered_coverage(shift):
        return sum(
            coefficient * number_of_multiples(join(divisor, shift))
            for divisor, coefficient in complement.items()
        )

    while sum(coefficient * number_of_multiples(divisor)
              for divisor, coefficient in complement.items()):
        # Permuting coordinates with the same selected-shift column leaves
        # the remaining targets invariant. Try one lex representative per orbit.
        classes = defaultdict(list)
        for coordinate in range(dimension):
            classes[tuple(shift[coordinate] for shift in chosen)].append(coordinate)
        adjacent = tuple(
            (left, right)
            for group in classes.values()
            for left, right in zip(group, group[1:])
        )
        representatives = (
            shift for shift in candidates if all(shift[left] >= shift[right] for left, right in adjacent)
        )
        winner = max(representatives, key=uncovered_coverage)
        assert uncovered_coverage(winner) > 0
        chosen.append(winner)
        for divisor, coefficient in tuple(complement.items()):
            common_multiple = join(divisor, winner)
            if sum(common_multiple) <= degree:
                complement[common_multiple] = complement.get(common_multiple, 0) - coefficient
        complement = {divisor: coefficient for divisor, coefficient in complement.items() if coefficient}
    return tuple(chosen)


def exact_cover(dimension: int, reserve: int, block: int, cap: int):
    """Exhaustively decide whether a cover can use at most cap shifts."""
    shifts, targets, masks = cover_masks(dimension, reserve, block)
    options = [
        tuple(index for index, mask in enumerate(masks) if mask & (1 << position))
        for position in range(len(targets))
    ]
    option_order = sorted(range(len(targets)), key=lambda position: len(options[position]))

    @cache
    def search(uncovered, budget):
        if not uncovered:
            return ()
        if not budget:
            return None
        coverage = tuple((uncovered & mask).bit_count() for mask in masks)
        if budget * max(coverage) < uncovered.bit_count():
            return None
        position = next(position for position in option_order if uncovered & (1 << position))
        for index in sorted(options[position], key=coverage.__getitem__, reverse=True):
            tail = search(uncovered & ~masks[index], budget - 1)
            if tail is not None:
                return (index, *tail)
        return None

    result = search((1 << len(targets)) - 1, cap)
    if result is None:
        return None
    return tuple(shifts[index] for index in result)


@dataclass(frozen=True)
class Public:
    committed: Histogram
    phase: int = 0
    prefix: int = 0


class Code:
    """The encoder and checker share the same cover and the public record."""

    def __init__(self, dimension: int, reserve: int, block: int, alphabet: int,
                 shifts: tuple[Histogram, ...]):
        self.names = verify_cover(dimension, reserve, block, alphabet, shifts)
        self.units = tuple(simplex(1, dimension))
        self.block = block
        self.alphabet = alphabet
        self.shifts = shifts
        self.buffers = tuple(tuple(simplex(reserve + phase, dimension)) for phase in range(block))
        self.ranks = tuple({value: rank for rank, value in enumerate(values)} for values in self.buffers)
        self.widths = tuple(
            min(len(shifts), alphabet ** (block - phase)) * len(values)
            for phase, values in enumerate(self.buffers)
        )

    def start(self):
        buffer = self.buffers[0][0]
        initial_offset = subtract((0,) * len(buffer), add(self.shifts[0], buffer))
        return Public(initial_offset), self.encode(0, 0, buffer)

    def encode(self, phase: int, suffix: int, buffer: Histogram) -> int:
        return suffix * len(self.buffers[phase]) + self.ranks[phase][buffer]

    def decode(self, phase: int, state: int):
        suffix, rank = divmod(state, len(self.buffers[phase]))
        return suffix, self.buffers[phase][rank]

    def total(self, public: Public, state: int) -> Histogram:
        suffix, buffer = self.decode(public.phase, state)
        full_name = public.prefix * self.alphabet ** (self.block - public.phase) + suffix
        return add(add(public.committed, self.shifts[full_name]), buffer)

    def send(self, public: Public, state: int, letter: int):
        suffix, buffer = self.decode(public.phase, state)
        digit_place = self.alphabet ** (self.block - public.phase - 1)
        digit, suffix = divmod(suffix, digit_place)
        combined = add(buffer, self.units[letter])
        if public.phase + 1 < self.block:
            return digit, self.encode(public.phase + 1, suffix, combined)
        new_name = self.names[combined]
        return digit, self.encode(0, new_name, subtract(combined, self.shifts[new_name]))

    def update(self, public: Public, digit: int) -> Public:
        prefix = public.prefix * self.alphabet + digit
        if public.phase + 1 < self.block:
            return Public(public.committed, public.phase + 1, prefix)
        return Public(add(public.committed, self.shifts[prefix]))

    def verify_transitions(self) -> int:
        """Check every valid abstract state and input, modulo committed translation."""
        transitions = 0
        for phase, buffers in enumerate(self.buffers):
            place = self.alphabet ** (self.block - phase)
            for name in range(len(self.shifts)):
                prefix, suffix = divmod(name, place)
                public = Public((0,) * len(self.units), phase, prefix)
                for buffer in buffers:
                    state = self.encode(phase, suffix, buffer)
                    assert 0 <= state < self.widths[phase]
                    for letter, unit in enumerate(self.units):
                        digit, updated_state = self.send(public, state, letter)
                        updated_public = self.update(public, digit)
                        assert 0 <= digit < self.alphabet
                        assert 0 <= updated_state < self.widths[updated_public.phase]
                        assert self.total(updated_public, updated_state) == add(self.total(public, state), unit)
                        transitions += 1
        return transitions

    def verify_streams(self, depth: int) -> int:
        dimension = len(self.units)
        start_public, start_state = self.start()
        checks = 0

        def visit(public, state, actual, remaining):
            nonlocal checks
            assert self.total(public, state) == actual
            checks += 1
            if remaining:
                for letter, unit in enumerate(self.units):
                    digit, updated_state = self.send(public, state, letter)
                    visit(self.update(public, digit), updated_state, add(actual, unit), remaining - 1)

        visit(start_public, start_state, (0,) * dimension, depth)
        return checks


def lex_shadow_sizes(dimension: int, cap: int):
    """The Macaulay minimum upper shadow, simultaneously for sizes 1 to cap."""
    degree = 0
    while size(degree, dimension) < cap:
        degree += 1
    shadow = 0
    for vector in islice(simplex(degree, dimension), cap):
        if degree == 0:
            shadow += dimension
        else:
            last_positive = max(index for index, count in enumerate(vector) if count)
            shadow += dimension - last_positive
        yield shadow


def shadow_threshold(dimension: int, alphabet: int, cap: int):
    """First cardinality whose minimum shadow fits alphabet equally sized fibers."""
    for cardinality, shadow in enumerate(lex_shadow_sizes(dimension, cap), start=1):
        if shadow <= alphabet * cardinality:
            return cardinality
    return None


def verify_macaulay(dimension: int, degree: int) -> int:
    compositions = tuple(simplex(degree, dimension))
    units = tuple(simplex(1, dimension))
    expansions = tuple(tuple(add(value, unit) for unit in units) for value in compositions)
    checked = 0
    for cardinality, minimum in enumerate(lex_shadow_sizes(dimension, len(compositions)), start=1):
        for family in combinations(expansions, cardinality):
            actual = len({value for expansion in family for value in expansion})
            assert actual >= minimum
            checked += 1
        assert len({value for expansion in expansions[:cardinality] for value in expansion}) == minimum
    return checked


def chunk_weights(dimension, reserve, remaining):
    """Exact law for the next chunk, including its terminal atom."""
    total = (reserve + remaining) * size(reserve + remaining, dimension)
    weights = [Fraction(dimension * size(reserve + remaining - i, dimension), total)
               for i in range(1, remaining)]
    weights.append(Fraction((reserve + dimension) * size(reserve, dimension), total))
    assert sum(weights) == 1
    return weights


def chunk_law(dimension, reserve, block):
    @cache
    def law(remaining):
        if not remaining:
            return {(0,) * dimension: Fraction(1)}
        masses = defaultdict(Fraction)
        weights = chunk_weights(dimension, reserve, remaining)
        for unit in simplex(1, dimension):
            for chunk, weight in enumerate(weights, 1):
                part = tuple(chunk * x for x in unit)
                for tail, p in law(remaining - chunk).items():
                    masses[add(part, tail)] += weight * p / dimension
        return masses

    return law(block)


def verify_chunks(dimension, reserve, block):
    law = chunk_law(dimension, reserve, block)
    assert len(law) == size(block, dimension) and sum(law.values()) == 1
    ratio = Fraction(size(reserve, dimension), size(reserve + block, dimension))

    @cache
    def direct(target):
        t = sum(target) - reserve
        if not t:
            return Fraction(1)
        weights = chunk_weights(dimension, reserve, t)
        return sum(weight * direct((*target[:i], value - j, *target[i + 1:])) / dimension
                   for i, value in enumerate(target)
                   for j, weight in enumerate(weights, 1) if j <= value)
    for y in simplex(reserve + block, dimension):
        p = direct(y)
        assert p >= ratio / min(dimension, 1 + max(y))
        if dimension <= 4 or block <= 2:
            assert p == sum(value for z, value in law.items() if dominates(y, z))
    return size(reserve + block, dimension)


def alteration(d, h, b, count):
    for a in range(20):
        assert count * (d + h + a) * size(h + a, d) >= (a + 1) * d * size(h + b + a, d)
    return 20


def replay_delays(code, r, word):
    """Check recovery and the virtual prefix condition, including startup."""
    public, private = code.start()
    actual = (0,) * len(code.units)
    virtual = []
    queue = []
    released = []
    reader = public
    for step, letter in enumerate(word, 1):
        actual = add(actual, code.units[letter])
        digit, private = code.send(public, private, letter)
        public = code.update(public, digit)
        virtual.append(digit)
        queue.append(digit)
        if step > r:
            visible = queue.pop(0)
            reader = code.update(reader, visible)
            released.append(visible)
        decoded = reader
        for pending in queue:
            decoded = code.update(decoded, pending)
        assert virtual == released + queue
        assert len(released) == max(0, step - r)
        assert decoded == public
        assert code.total(decoded, private) == actual
    return len(word)


def demos():
    shifts_checked = transitions = prefixes = delays = 0
    for d, k, h, b, minimum in (
        (2, 2, 0, 1, 2), (3, 2, 1, 2, 4),
        (4, 2, 3, 2, 4), (4, 3, 1, 2, 6),
    ):
        assert exact_cover(d, h, b, minimum - 1) is None
        shifts = exact_cover(d, h, b, minimum)
        assert shifts is not None and len(shifts) == minimum
        code = Code(d, h, b, k, shifts)
        transitions += code.verify_transitions()
        prefixes += code.verify_streams(2 * b + 1)
        shifts_checked += alteration(d, h, b, minimum)
        for r in range(5):
            for word in product(range(d), repeat=4):
                delays += replay_delays(code, r, word)
        print(f"d={d} K={k} h={h} b={b}: {minimum} shifts, widths {code.widths}")
    print(f"{transitions} updates, {prefixes} prefixes, {delays} delayed readouts")
    print(f"{shifts_checked} alteration comparisons")

    cases = tuple((d, n) for d, n in product(range(2, 6), range(5)) if size(n, d) <= 15)
    count = sum(verify_macaulay(d, n) for d, n in cases)
    print(f"Macaulay: all {count} nonempty families in {len(cases)} small layers")
    for k in (2, 3, 4):
        thresholds = tuple(shadow_threshold(d, k, 10000) for d in range(2, 9))
        print(f"First local shadow fit, K={k}, d=2 through 8: {thresholds}")

    count = sum(verify_chunks(d, h, b)
                for d, h, b in product(range(2, 6), range(5), range(1, 6)))
    print(f"Chunk bounds on {count} targets")
    for d, h, b in product(range(2, 6), range(4), range(1, 4)):
        assert greedy_cover(d, h, b) == type_greedy_cover(d, h, b)
    print("48 matching greedy covers")


def cover_lifts():
    grouped = scaled = 0
    for d, h, b in product(range(2, 5), range(3), range(1, 4)):
        original = greedy_cover(d, h, b)
        for k in (2, 3):
            # Every group has size k except possibly the last.
            big = d * k - 1
            names = set(original)
            lifted = tuple(x for x in simplex(b, big)
                           if tuple(sum(x[i:i + k]) for i in range(0, big, k)) in names)
            assert len(lifted) <= k**b * len(original)
            grouped += len(verify_cover(big, h, b, len(lifted), lifted))
            multiplied = tuple(tuple(v * k for v in z) for z in original)
            scaled += len(verify_cover(d, h * k + d * (k - 1), b * k,
                                       len(original), multiplied))
    print(f"Grouping and rounding lifts: {grouped} and {scaled} targets")


def share():
    # A binary shift name of length two combined with an independent
    # binary payload of length two becomes a two-digit base-four name.
    d, h, b, k = 3, 1, 2, 4
    shifts = exact_cover(d, h, b, 4)
    code = Code(d, h, b, 2, shifts)
    checked = 0
    for word in product(range(d), repeat=5):
        for payload in product(range(4), repeat=3):
            public, state = code.start()
            names, encoded = [], []
            for i, mark in enumerate(word):
                if i % b == 0:
                    name = code.decode(0, state)[0]
                    names.append(name)
                    encoded.append(tuple(divmod(name * 4 + payload[i // b], k)))
                digit, state = code.send(public, state, mark)
                public = code.update(public, digit)
                actual = tuple(word[:i + 1].count(j) for j in range(d))
                for delay in range(4):
                    complete = max(0, i + 1 - delay) // b
                    seen = tuple(divmod(k * x + y, 4) for x, y in encoded[:complete])
                    assert tuple(pair[1] for pair in seen) == payload[:complete]
                    # Only names for unfinished blocks plus the buffer are needed.
                    decoded = [pair[0] for pair in seen] + names[complete:]
                    observed = code.start()[0].committed
                    for index in decoded:
                        observed = add(observed, shifts[index])
                    unsent, buf = code.decode(public.phase, state)
                    if not public.phase:
                        observed = add(observed, shifts[unsent])
                    assert add(observed, buf) == actual
                    checked += 1
    print(f"Shared record: {checked} histogram and message-prefix recoveries")


if __name__ == "__main__":
    demos()
    cover_lifts()
    share()
