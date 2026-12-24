"""A small exact extractor for the one-observation problem.

data[report][action] is a set of task IDs that can fail for this decision.
For a claim about inability these must be justified exclusions. An unsuccessful
reader is not evidence against an untried proof.
"""
from dataclasses import dataclass


@dataclass
class Certificate:
    rows: frozenset
    # For every row, a rule that misses just t-1 of the other retained rows.
    repairs: dict


def restrict(data, rows):
    return {label: {a: frozenset(bad) & rows for a, bad in menu.items()}
            for label, menu in data.items()}


def losses(data, rule):
    return frozenset().union(*(menu[rule[i]] for i, menu in data.items()))


def below(data, t):
    """Return an actual deterministic rule missing fewer than t rows, or None."""
    if t <= 0:
        return None
    if any(not menu for menu in data.values()):
        raise ValueError("every report needs at least one option")
    rows = {}
    menus = []
    for i, menu in data.items():
        masks = {}
        for a, bad in menu.items():
            mask = 0
            for x in bad:
                mask |= 1 << rows.setdefault(x, len(rows))
            masks.setdefault(mask, a)
        minimal = []
        for mask in sorted(masks, key=int.bit_count):
            if not any(old & ~mask == 0 for old in minimal):
                minimal.append(mask)
        menus.append((i, masks, minimal))
    seen = set()

    def search(paid):
        if paid in seen:
            return None
        seen.add(paid)
        left = t-paid.bit_count()
        moves = None
        reserved = 0
        bound = 0
        for _, _, menu in menus:
            if any(v & ~paid == 0 for v in menu):
                continue
            # A successful completion has to pay one of these sets in full.
            allowed = tuple(v & ~paid for v in menu if (v & ~paid).bit_count() < left)
            if not allowed:
                return None
            # Reserve fresh rows. Their minimum compulsory cost is additional
            # because they have not contributed to an earlier lower bound.
            fresh = min((v & ~reserved).bit_count() for v in allowed)
            if fresh:
                bound += fresh
                if bound >= left:
                    return None
                for v in allowed:
                    reserved |= v
            if moves is None or len(allowed) < len(moves):
                moves = allowed
        if moves is None:
            return {i: masks[next(v for v in menu if v & ~paid == 0)]
                    for i, masks, menu in menus}
        for addition in sorted(moves, key=int.bit_count):
            ok = search(paid | addition)
            if ok is not None:
                return ok
        return None

    return search(0)


def extract(data, t):
    """Give an inclusion-minimal witness or, if none exists, a defeating rule.

    A single pass suffices since a recorded repair survives further deletions.
    """
    if t < 1:
        raise ValueError("positive threshold required")
    rows = frozenset().union(*(bad for menu in data.values() for bad in menu.values()))
    rule = below(data, t)
    if rule is not None:
        return rule
    repairs = {}
    for x in sorted(rows, key=repr):
        smaller = rows-{x}
        repair = below(restrict(data, smaller), t)
        if repair is None:
            rows = smaller
        else:
            repairs[x] = repair
    return Certificate(rows, repairs)


def verify(data, t, cert):
    """Recheck the threshold and every one-row repair, including overlaps."""
    if not isinstance(cert, Certificate):
        return set(cert) == set(data) and len(losses(data, cert)) < t
    sub = restrict(data, cert.rows)
    if below(sub, t) is not None or cert.rows != cert.repairs.keys():
        return False
    for x, repair in cert.repairs.items():
        failed = losses(sub, repair)
        if len(failed) != t or x not in failed:
            return False
    return True
