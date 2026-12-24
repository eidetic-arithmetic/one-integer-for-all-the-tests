"""A gap version of failure certificates. Requires no enumeration of edges.

Given 1 <= goal <= full, return either rows still forcing goal misses
or an actual rule on all the rows missing fewer than full. In the
overlap both answers are valid. Search for the small rule may be slow.
"""
from collections import defaultdict
from dataclasses import dataclass

from tolerance import below, losses, restrict


@dataclass
class Evidence:
    rows: frozenset


@dataclass
class Round:
    old: frozenset
    paid: frozenset
    edges: tuple
    rule: dict
    records: tuple


def pack(data, paid, count, records=None):
    """Return count disjoint, unpaid edges or a rule using the rows reached."""
    support = set(paid)
    edges = []
    rule = {}
    for report, menu in data.items():
        while True:  # Paying one edge need not finish this report.
            entry = {}
            for choice, bad in menu.items():
                available = bad-support
                if not available:
                    rule[report] = choice
                    break
                entry[choice] = min(available, key=repr)
            else:
                if records is not None:
                    records.append((report, entry))
                edge = frozenset(entry.values())
                edges.append(edge)
                if len(edges) == count:
                    return tuple(edges)
                support.update(edge)
                continue
            break
    return rule


def groups(data):
    """Split reports only when they have disjoint sets of charged tasks."""
    owners = defaultdict(list)
    for key, menu in data.items():
        for row in frozenset().union(*menu.values()):
            owners[row].append(key)
    seen = set()
    for key in data:
        if key in seen:
            continue
        part = {}
        todo = [key]
        while todo:
            i = todo.pop()
            if i in seen:
                continue
            seen.add(i)
            part[i] = data[i]
            for row in frozenset().union(*data[i].values()):
                todo.extend(owners.pop(row, ()))
        yield part


def cheap(data, goal):
    parts = list(groups(data))
    if len(parts) <= 1:
        return below(data, goal)
    rule = {}
    for part in parts:
        best = below(part, goal)
        if best is None:
            return None
        hi = len(losses(part, best))
        lo = 0
        while hi > lo:
            mid = (lo+hi)//2
            trial = below(part, mid+1)
            if trial is None:
                lo = mid+1
            else:
                best = trial
                hi = len(losses(part, best))
        rule.update(best)
        goal -= hi
    return rule


def retain(data, goal, full, trace=None):
    if not 1 <= goal <= full or any(not m for m in data.values()):
        raise ValueError("positive ordered thresholds and nonempty menus required")
    data = {i: {a: frozenset(f) for a, f in menu.items()} for i, menu in data.items()}
    r = max(map(len, data.values()), default=1)
    # A maximal initial packing gives a cover. Stop at full edges since
    # these already certify the full assertion.
    initial = pack(data, set(), full)
    if not isinstance(initial, dict):
        return Evidence(frozenset().union(*initial))
    old = losses(data, initial)
    if len(old) < full:
        return initial

    h = (full-goal)//r+1
    while True:
        rule = cheap(restrict(data, old), goal)
        if rule is None:
            return Evidence(old)
        paid = losses(data, rule) & old
        records = [] if trace is not None else None
        edges = pack(data, paid, h, records)
        if isinstance(edges, dict):
            assert len(losses(data, edges)) < full
            return edges
        if trace is not None:
            trace.append(Round(old, paid, edges, rule, tuple(records)))
        old = old.union(*edges)
