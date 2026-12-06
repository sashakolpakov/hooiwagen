"""Deterministic AND-circuit feasibility from input rank growth in a gate order.

Affine forms have constant at bit 0 and variable i at bit i+1. Gate i writes
wire m+i as L_i*M_i + correction_i. The final affine forms must all equal zero.
"""

from functools import cache
from itertools import combinations
from math import comb
from random import Random

from gate_parity_readout import BinarySums, evaluate, restrict
from quadratic_carry_readout import affine_space, lift, support


def insert(pivots, row):
    while row:
        lead = row.bit_length() - 1
        if lead not in pivots:
            pivots[lead] = row
            return True
        row ^= pivots[lead]
    return False


def rank(rows):
    pivots = {}
    for row in rows:
        insert(pivots, row)
    return len(pivots)


def gate_order(m, gates, budget):
    """Peel a fresh sink greedily, otherwise charge a branch to the budget."""
    mask = (1 << m) - 1
    parts = [((L >> 1) & mask, (M >> 1) & mask) for L, M, _ in gates]
    deps = [(L | M | C) >> (m + 1) for L, M, C in gates]
    if any(used >> i for i, used in enumerate(deps)):
        raise ValueError("The original circuit must be acyclic in written order")

    @cache
    def total(live):
        return rank(x for i in support(live) for x in parts[i])

    @cache
    def order(live, b):
        if not live:
            return ()
        has_user = 0
        for i in support(live):
            has_user |= deps[i]
        sinks = list(support(live & ~has_user))
        for i in sinks:
            rest = live ^ (1 << i)
            if total(live) > total(rest):
                before = order(rest, b)
                return None if before is None else before + (i,)
        if not b:
            return None
        for i in sinks:
            before = order(live ^ (1 << i), b - 1)
            if before is not None:
                return before + (i,)
        return None

    return order((1 << len(gates)) - 1, budget)


def normalize_gates(m, gates, equations):
    # Keep each AND output itself as a wire. An XOR correction can mention
    # coordinates not revealed until after this gate; substitute it downstream.
    original = [2 << i for i in range(m)]

    def translate(form):
        out = form & 1
        for j in support(form >> 1):
            out ^= original[j]
        return out

    pure = []
    for i, (L, M, C) in enumerate(gates):
        pure.append((translate(L), translate(M), 0))
        original.append((2 << (m + i)) ^ translate(C))
    return pure, [translate(f) for f in equations]


def external_pins(m, gates, equations):
    """Eliminate gate-output pivots to expose all constraints only on x."""
    pivots = {}
    for eq in equations:
        insert(pivots, eq)
    external = [(f >> 1, f & 1) for f in pivots.values() if not f >> (m + 1)]
    space = affine_space(m, external)
    if space is None:
        return None
    base, dirs = space
    cut = (2 << m) - 1

    def pulled(form):
        return restrict(form & cut, base, dirs) | ((form >> (m + 1)) << (1 + len(dirs)))

    checks = [pulled(f) for f in pivots.values() if f >> (m + 1)]
    return base, dirs, [tuple(pulled(f) for f in g) for g in gates], checks


class Basis:
    def __init__(self):
        self.vectors = []
        self.pivots = {}

    def extend(self, v):
        orig = v
        code = 0
        while v:
            i = v.bit_length() - 1
            if i not in self.pivots:
                j = len(self.vectors)
                self.vectors.append(orig)
                self.pivots[i] = v, code ^ (1 << j)
                return j
            w, tags = self.pivots[i]
            v ^= w
            code ^= tags
        return None

    def coords(self, v):
        tags = 0
        while v:
            w, t = self.pivots[v.bit_length() - 1]
            v ^= w
            tags ^= t
        return tags


def features(word, width, degree):
    """Evaluate all squarefree monomials, grouped by degree and colex index."""
    ones = tuple(support(word))
    out = 1
    offset = 1
    for k in range(1, min(degree, len(ones)) + 1):
        for subset in combinations(ones, k):
            idx = offset + sum(comb(i, j) for j, i in enumerate(subset, 1))
            out |= 1 << idx
        offset += comb(width, k)
    return out


def search(m, gates, equations, bad_budget):
    gates, equations = normalize_gates(m, gates, equations)
    start = external_pins(m, gates, equations)
    if start is None:
        return "empty", None, {}
    initial, frame, gates, equations = start
    raw = len(frame)
    order = gate_order(raw, gates, bad_budget)
    if order is None:
        return "rank budget", None, {}
    mask = (1 << raw) - 1
    basis = Basis()
    steps = []
    bad = 0
    for i in order:
        picked = []
        for s, form in enumerate(gates[i][:2]):
            j = basis.extend((form >> 1) & mask)
            if j is not None:
                picked.append((s, j))
        steps.append((i, picked))
        bad += int(not picked)
    other = []
    for i in range(raw):
        j = basis.extend(1 << i)
        if j is not None:
            other.append(j)
    assert len(basis.vectors) == raw

    def remap(form):
        return (
            ((form >> (raw + 1)) << (raw + 1))
            | (basis.coords((form >> 1) & mask) << 1)
            | (form & 1)
        )

    gates = [tuple(remap(f) for f in gate) for gate in gates]
    accepts = [remap(f) for f in equations]
    degree = len(accepts) + bad
    width = raw + len(gates) + bad
    records = [0]
    max_reps = 1
    visited = 0

    def extend(updates):
        nonlocal records, max_reps, visited
        pivots = {}
        reps = []
        for word in updates:
            visited += 1
            if insert(pivots, features(word, width, degree)):
                reps.append(word)
        records = reps
        max_reps = max(max_reps, len(records))

    def gate_step(old, i, picked, checkslot):
        L, M, C = gates[i]
        for previous in old:
            for switches in range(1 << max(1, len(picked))):
                word = previous
                if picked:
                    for k, (side, j) in enumerate(picked):
                        # The selected external linear part is basis element j.
                        # Its wire bit y_j was zero until this assignment.
                        switch = (switches >> k) & 1
                        word |= (evaluate((L, M)[side], word) ^ switch) << j
                else:
                    literal = switches
                    good = 1 ^ literal ^ evaluate(L, word)
                    word |= good << checkslot
                left = evaluate(L, word) if picked else literal
                val = (left & evaluate(M, word)) ^ evaluate(C, word)
                yield word | (val << (raw + i))

    bad_seen = 0
    for i, picked in steps:
        snapshot = records
        extend(gate_step(snapshot, i, picked, raw + len(gates) + bad_seen))
        bad_seen += int(not picked)
    for j in other:
        snapshot = records
        extend(w | (s << j) for w in snapshot for s in (0, 1))
    stats = {
        "free": raw,
        "gates": len(gates),
        "dependent": bad,
        "output_pins": len(accepts),
        "degree": degree,
        "largest_span": max_reps,
        "attempted": visited,
    }
    for w in records:
        if any(evaluate(eq, w) for eq in accepts):
            continue
        if (w >> (raw + len(gates))) != (1 << bad) - 1:
            continue
        x = sum(((w & basis.coords(1 << i)).bit_count() % 2) << i for i in range(raw))
        return "witness", lift(initial, frame, x), stats
    return "empty", None, stats


def as_gates(program):
    m = program.physical
    return [(a, b, e ^ (2 << (m + i))) for i, (a, b, e) in enumerate(program.gates)]


def actual(m, gates, equations, x):
    raw = x
    for i, (a, b, c) in enumerate(gates):
        raw |= ((evaluate(a, raw) & evaluate(b, raw)) ^ evaluate(c, raw)) << (m + i)
    return not any(evaluate(eq, raw) for eq in equations)


def comparisons():
    rng = Random(418)
    for m in range(1, 8):
        for _ in range(9):
            t = rng.randrange(6)
            gates = [tuple(rng.randrange(2 << (m + i)) for j in range(3)) for i in range(t)]
            checks = [rng.randrange(2 << (m + t)) for j in range(rng.randrange(3))]
            status, x, _ = search(m, gates, checks, t)
            possible = {v for v in range(1 << m) if actual(m, gates, checks, v)}
            assert (status == "witness") == bool(possible)
            if x is not None:
                assert x in possible


def replay():
    comparisons()
    # All 32 ANDs introduce fresh literal pairs; the parity of their outputs
    # has an even nonzero accepting population. Its exact count is elementary.
    t = 32
    m = 2 * t
    gates = [(2 << (2 * i), 2 << (2 * i + 1), 0) for i in range(t)]
    check = 1 ^ (((1 << t) - 1) << (m + 1))
    status, x, stats = search(m, gates, [check], 0)
    count = ((1 << (2 * t)) - (1 << t)) // 2
    assert status == "witness" and actual(m, gates, [check], x) and count > 0 and count % 2 == 0
    print("Independent ANDs, even count, certificate", count, stats)
    cycle = [(2 << a, 2 << b, 0) for a, b in ((0, 1), (2, 3), (1, 2), (3, 0))]
    assert gate_order(4, cycle, 0) is None
    arrangement = gate_order(4, cycle, 1)
    assert arrangement is not None

    def defect(order):
        rows = []
        failures = 0
        for i in order:
            prior = rank(rows)
            rows.extend(f >> 1 for f in cycle[i][:2])
            failures += int(rank(rows) == prior)
        return failures

    assert defect(range(4)) == 2 and defect(arrangement) == 1
    print("Cycle dependent gates in written and selected orders", 2, 1, arrangement)

    # This finite fixture was selected by screening input roots, signs, raw
    # multiples and one physical pin; the solver receives no winning switches.
    # Match the exact score using a unique
    # full-adder transcript. The independent physical audit checks all words.
    n, p, omega = 8, 17, 3
    weights = [((-1) ** i) * ((pow(omega, i, p) + p // 2) % p - p // 2) for i in range(n)]
    program = BinarySums(n)
    program.add(weights, -17)
    program.pin(4, 1)
    gates = as_gates(program)
    for b in range(len(gates) + 1):
        status, x, stats = search(n, gates, program.equations, b)
        if status != "rank budget":
            break
    possible = [
        v for v in range(1 << n) if ((v >> 4) & 1) and sum(weights[i] for i in support(v)) == -17
    ]
    assert len(possible) == 2 and x in possible and actual(n, gates, program.equations, x)
    assert (
        x.bit_count() == 3
        and len({s * pow(omega, i, p) % p for i in range(n) for s in (-1, 1)}) == 2 * n
    )
    assert stats["dependent"] == 1 and stats["output_pins"] == 4
    print(
        "Native pinned score, true multiplicity, physical support and certificate",
        len(possible),
        tuple(support(x)),
        stats,
    )


if __name__ == "__main__":
    replay()
