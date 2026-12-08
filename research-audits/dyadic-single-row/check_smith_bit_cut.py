"""Solve small coefficient-norm problems by a compressed Smith bit-row trellis."""

from collections import Counter
from dataclasses import dataclass, field
from fractions import Fraction
from itertools import product
from math import isqrt


def restrict(row, columns):
    return tuple(row[i] for i in columns)


def remove_multiple(vector, scale, other):
    if scale:
        for i, value in enumerate(other):
            vector[i] -= scale * value


def coordinates(basis, target):
    """Exact coordinates of target in independent rows, or None if outside."""
    rank = len(basis)
    echelon = []
    for i, original in enumerate(basis):
        row = list(map(Fraction, original))
        expression = [int(i == j) for j in range(rank)]
        for pivot, reducer, reduction in echelon:
            factor = row[pivot]
            remove_multiple(row, factor, reducer)
            remove_multiple(expression, factor, reduction)
        pivot = next(j for j, value in enumerate(row) if value)
        divisor = row[pivot]
        echelon.append((pivot, tuple(v / divisor for v in row),
                        tuple(v / divisor for v in expression)))
    row = list(map(Fraction, target))
    answer = [Fraction(0)] * rank
    for pivot, reducer, expression in echelon:
        factor = row[pivot]
        remove_multiple(row, factor, reducer)
        remove_multiple(answer, -factor, expression)
    return None if any(row) else tuple(answer)


@dataclass(frozen=True)
class Row:
    coefficients: tuple
    name: str
    end: bool


@dataclass(frozen=True)
class Cut:
    exposed: tuple
    pivots: tuple
    basis: tuple


def bit_layout(dimension, checks):
    rows = []
    variables = dimension + len(checks)
    for j, (modulus, coefficients) in enumerate(checks):
        if (modulus <= 0 or len(coefficients) != dimension
                or any(2 * abs(a) > modulus for a in coefficients)):
            raise ValueError("need a positive modulus and centered coefficients")
        full = list(coefficients) + [0] * len(checks)
        full[dimension + j] = -modulus
        for bit in range(modulus.bit_length()):
            mask = tuple(((v > 0) - (v < 0)) * ((abs(v) >> bit) & 1)
                         for v in full)
            rows.append(Row(mask, f"{j}.{bit}", bit + 1 == modulus.bit_length()))
    first = [next((i for i, row in enumerate(rows) if row.coefficients[j]), len(rows))
             for j in range(variables)]
    if any(i == len(rows) for i in first):
        # Variables with identically zero coefficient still belong to the source.
        assert all(first[i] < len(rows) for i in range(dimension, variables))
        rows.append(Row((0,) * variables, "unused", True))
    events = []
    for at in range(len(rows)):
        events.extend(("introduce", i) for i, birth in enumerate(first) if birth == at)
        events.append(("read", at))
    cuts, known = [], []
    unread = 0
    for step in range(len(events) + 1):
        exposed = tuple(known)
        pivots, basis = [], []
        for future in range(unread, len(rows)):
            restricted = restrict(rows[future].coefficients, exposed)
            if coordinates(basis, restricted) is None:
                pivots.append(future)
                basis.append(restricted)
        cuts.append(Cut(exposed, tuple(pivots), tuple(basis)))
        if step < len(events):
            action, index = events[step]
            if action == "introduce":
                known.append(index)
            else:
                assert index == unread
                unread += 1
    return rows, events, cuts


def dot(row, values):
    return sum(a * b for a, b in zip(row, values))


def integer_read(expression, values):
    value = Fraction(dot(expression, values))
    assert value.denominator == 1
    return value.numerator


@dataclass
class Entry:
    cost: int
    parents: list = field(default_factory=list)


@dataclass
class Run:
    ranks: list
    states: list
    work: Counter
    min_cost: int | None
    winners: set
    fractional_reads: int


def solve(dimension, checks, cap):
    if dimension < 0 or cap < 0:
        raise ValueError("dimension and cap must be nonnegative")
    rows, events, cuts = bit_layout(dimension, checks)
    zero_key = (0, False, ())
    layers = [{zero_key: Entry(0)}]
    stats = Counter()
    fractional_reads = 0
    for step, (action, index) in enumerate(events):
        old_cut, new_cut = cuts[step], cuts[step + 1]
        reading = action == "read"
        need_rows = (index,) + new_cut.pivots if reading else new_cut.pivots
        old_reads = [coordinates(old_cut.basis,
                                 restrict(rows[i].coefficients, old_cut.exposed))
                     for i in need_rows]
        assert all(expression is not None for expression in old_reads)
        fractional_reads += sum(any(c.denominator > 1 for c in expression)
                                for expression in old_reads)
        if reading:
            coefficients = [0] * len(need_rows)
            alphabet = (0,)
        else:
            coefficients = [rows[i].coefficients[index] for i in need_rows]
            radius = isqrt(cap if index < dimension else dimension * cap)
            alphabet = range(-radius, radius + 1)
        next_layer = {}
        for old_key, entry in layers[-1].items():
            carry, nonzero, retained = old_key
            if reading and (index == 0 or rows[index - 1].end):
                assert carry == 0
            before = [integer_read(expression, retained) for expression in old_reads]
            for value in alphabet:
                stats["attempts"] += 1
                stats[action] += 1
                source_value = value if not reading and index < dimension else 0
                cost = entry.cost + source_value * source_value
                if cost > cap:
                    stats["cap"] += 1
                    continue
                evaluations = tuple(b + c * value for b, c in zip(before, coefficients))
                if reading:
                    subtotal = carry + evaluations[0]
                    if subtotal % 2:
                        stats["odd"] += 1
                        continue
                    next_carry = subtotal // 2
                    if rows[index].end and next_carry:
                        stats["end"] += 1
                        continue
                    next_values = evaluations[1:]
                else:
                    next_carry, next_values = carry, evaluations
                key = (next_carry, nonzero or source_value != 0, next_values)
                parent = (old_key, value)
                previous = next_layer.get(key)
                if previous is None or cost < previous.cost:
                    stats["new" if previous is None else "replaced"] += 1
                    next_layer[key] = Entry(cost, [parent])
                elif cost == previous.cost:
                    stats["tied"] += 1
                    previous.parents.append(parent)
                else:
                    stats["dearer"] += 1
        layers.append(next_layer)

    def traceback(i, key, assigned):
        if i == 0:
            assert key == zero_key
            yield tuple(assigned)
            return
        action, index = events[i - 1]
        for predecessor, value in layers[i][key].parents:
            updated = assigned.copy()
            if action == "introduce":
                updated[index] = value
            yield from traceback(i - 1, predecessor, updated)

    true_key = (0, True, ())
    optimum = layers[-1].get(true_key)
    winners = set()
    if optimum is not None:
        for values in traceback(len(events), true_key, [None] * (dimension + len(checks))):
            x, slacks = values[:dimension], values[dimension:]
            assert any(x) and sum(v * v for v in x) == optimum.cost <= cap
            assert all(dot(a, x) == d * z for (d, a), z in zip(checks, slacks))
            assert x not in winners
            winners.add(x)
    assert stats["attempts"] == sum(stats[k] for k in
        ("cap", "odd", "end", "new", "replaced", "tied", "dearer"))
    return Run([len(c.basis) for c in cuts], [len(layer) for layer in layers], stats,
               optimum.cost if optimum else None, winners, fractional_reads)


def brute(dimension, checks, cap):
    """Direct integer congruences, with no binary rows or slack variables."""
    radius = isqrt(cap)
    best, words = None, set()
    for x in product(range(-radius, radius + 1), repeat=dimension):
        grade = dot(x, x)
        if not any(x) or grade > cap or (best is not None and grade > best):
            continue
        if any(dot(x, a) % d for d, a in checks):
            continue
        if best != grade:
            best, words = grade, set()
        words.add(x)
    return best, words


def replay():
    mixed = [(4, (1, 1, 2, 0)), (8, (0, 1, -2, 1))]
    examples = [
        ("split-17", 4, [(17, (1, 2, 4, 8))]),
        ("mixed-4-8", 4, mixed),
        ("fractional-reconstruction", 4, [(64, (23, 11, 13, 23))]),
        ("zero-coefficients", 3, [(3, (0, 0, 0)), (4, (0, 0, 0))]),
        ("no-checks", 2, []),
        ("no-source", 0, [(3, ())]),
    ]
    assert pow(2, 4, 17) == 16
    assert all(brute(4, [check], 5)[0] == 1 for check in mixed)
    assert brute(4, mixed, 5)[0] == 3
    cases = 0
    total = Counter()
    for name, dim, checks in examples:
        costs, ties = [], []
        for cap in range(6):
            run = solve(dim, checks, cap)
            assert (run.min_cost, run.winners) == brute(dim, checks, cap)
            costs.append(run.min_cost)
            ties.append(len(run.winners))
            total.update(run.work)
            cases += 1
        print(name, "caps=0..5", "costs", costs, "winner counts", ties)
        print("  cap=5 ranks", run.ranks, "states", run.states,
              "fractional maps", run.fractional_reads)
        print("  cap=5 attempts(introduce,read)", (run.work["introduce"], run.work["read"]),
              "rejected(cap,odd,end,dearer)",
              tuple(run.work[k] for k in ("cap", "odd", "end", "dearer")))
        if name == "fractional-reconstruction":
            assert run.fractional_reads > 0
    print("verified cases", cases, "all-cap attempts", total["attempts"],
          "by(introduce,read)", (total["introduce"], total["read"]),
          "rejected(cap,odd,end,dearer)",
          tuple(total[k] for k in ("cap", "odd", "end", "dearer")))


if __name__ == "__main__":
    replay()
