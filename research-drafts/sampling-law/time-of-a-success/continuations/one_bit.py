"""One private bit between observations, with public feedback.

Both ends run Reader(weights). Before each trial the sender calls transmit
and retains only its returned flag. Pass the returned symbol to read at
both ends. None is a visible failure. Dates and trial numbers start at one.

Readout for small success probabilities uses Block results. Readout for
small error uses reader.keep BEFORE read and reader.increment AFTER read,
only on an interval with the true last stage and epoch >= that stage.
The two uses are proved separately in one-private-bit.tex.
"""

from dataclasses import dataclass

from batches import complete
from first_hit import restore, send
from last_question import parameters


@dataclass(frozen=True)
class Block:
    first: int                  # trial number of the first data success
    tag: int                    # trial number of its tag
    epoch: int
    order: tuple                # displayed 0,1,2,3 -> actual cells
    counts: tuple               # ordinary symbols or first rare type


def reconstruct(blocks, dates, successes, rng, cutoff=1):
    """Combine whole blocks in a trial interval, then fill erased positions.

    Pass the retained dates in desired order and the total visible number
    of successes including pilots, tags and partial blocks. Omit groups of
    fewer than cutoff blocks. The last output cell is the remainder.
    Only use with the readiness and coverage conditions of the paper.
    """
    groups = {}
    for record in blocks:
        key = record.epoch, record.order
        num, counts = groups.get(key, (0, (0,)*4))
        groups[key] = num+1, tuple(x+y for x, y in zip(counts, record.counts))
    if len(set(dates)) != len(dates):
        raise ValueError("need distinct dates")
    ans = [0]*(len(dates)+1)
    for (a, order), (num, counts) in groups.items():
        if num < cutoff:
            continue
        if any(i < a or i > a+2 for i in dates):
            raise ValueError("a retained date is not isolated")
        y = restore(a**5, counts, rng)
        part = [y[order.index(i-a+1)] for i in dates]
        for i, v in enumerate(part):
            ans[i] += v
        ans[-1] += sum(y)-sum(part)
    return complete(ans, successes-sum(ans), rng)


def transmit(public, flag, date):
    """Only flag is private. Reset it on entry to a new public mode."""
    if flag not in (0, 1):
        raise ValueError("expected a bit")
    kind = public.kind
    if date is None:
        return None, flag
    if kind == "ask":
        if date > public.stage:
            return 1, 0
        return 0, int(date == public.stage)
    if kind == "count":
        z = flag + int(date == public.stage)
        if z == public.target:
            return 1, 0
        return 0, z - int(public.target == 0)
    if kind == "pilot":
        return int(public.cell(date) == public.phase % 4), 0
    if kind == "tag":
        return flag, 0
    if kind == "probe":
        return int(date > public.epoch), 0
    return send(flag if public.slot else 0, public.previous,
                public.order.index(public.cell(date)))


class Reader:
    """Public state, just before trial trials+1. Weights are indexed from 0."""

    def __init__(self, weights):
        self.weights = weights
        self.trials = self.successes = 0
        self.stage = 1
        self.target = None
        self.increment = 0
        self._enter(1)

    def _enter(self, a):
        self.epoch = a
        self.end = int(a**4 * parameters(self.weights, a)[1])
        self.width, self.pilots = a**5, 4*a**7
        self.phase = self.slot = 0
        self.tally = [0]*4
        self.order = None
        self.previous = self.ones = self.first = 0
        # Do not erase a pending count just because the calendar changed.

    def cell(self, date):
        return date-self.epoch+1 if self.epoch <= date <= self.epoch+2 else 0

    @property
    def kind(self):
        if self.stage < self.epoch:
            return "ask" if self.target is None else "count"
        if self.phase < self.pilots:
            return "pilot"
        if self.slot == self.width:
            return "tag"
        if self.slot > self.width:
            return "probe"
        return "data"

    @property
    def keep(self):
        """Is the next trial a data trial for the last-stage readout?"""
        return self.kind in ("ask", "count", "data")

    def _accept(self, bit):
        kind = self.kind
        if kind == "ask":
            if bit:
                self.stage += 1
            else:
                self.target = 0
        elif kind == "count":
            if bit:
                self.increment = self.target
                self.target = None
            else:
                self.increment = int(self.target == 0)
                self.target = 2-self.target
        elif kind == "pilot":
            self.tally[self.phase % 4] += bit
            self.phase += 1
            if self.phase == self.pilots:
                self.order = tuple(sorted(range(4), key=lambda i: -self.tally[i]))
        elif kind == "data":
            if not self.slot:
                self.first, self.ones = self.trials, 0
            self.ones += bit
            self.previous = bit
            self.increment = int(self.order[bit] == 1)
            self.slot += 1
        elif kind == "tag":
            self.slot += 1
            if bit:
                counts = (0, 0, 1-self.previous, self.previous)
            else:
                counts = (self.width-self.ones, self.ones, 0, 0)
            return Block(self.first, self.trials, self.epoch, self.order, counts)
        else:
            self.slot = 0
            if bit:
                self.stage = self.epoch+1
        return None

    def read(self, bit):
        """Observe one public symbol. Return a completed report if available."""
        if bit not in (None, 0, 1):
            raise ValueError("expected a bit or None")
        self.trials += 1
        self.increment = 0
        report = None
        if bit is not None:
            self.successes += 1
            report = self._accept(bit)
        if self.trials == self.end:
            self._enter(self.epoch+1)
        return report
