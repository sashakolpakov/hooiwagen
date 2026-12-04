"""Actual finite-field moment witnesses in a fixed cyclic interval, without a p-table.

The physical domain is an integer coefficient shell or ball. For every fixed site
and next digit, observe(prefix + digit) must be a linear image of observe(prefix)
on the field in use. Include a constant coordinate for affine measurements.
This implementation computes exact row spans. Approximate count/state preparation
by one-sided cumulative sketches is a separate theoretical extension.
"""
from collections import defaultdict
from math import isqrt
from random import Random


def independent(records, observe, field):
    pivots = {}
    chosen = []
    for record in records:
        row = [value % field for value in observe(record[1])]
        for j in sorted(pivots):
            if row[j]:
                factor = row[j]
                row = [(a - factor * b) % field for a, b in zip(row, pivots[j])]
        pivot = next((j for j, value in enumerate(row) if value), None)
        if pivot is not None:
            unit = pow(row[pivot], -1, field)
            pivots[pivot] = [value * unit % field for value in row]
            chosen.append(record)
    return chosen


def digit_steps(weights, p, budget, scale):
    radius = isqrt(budget)
    rows = []
    for w in weights:
        row = []
        for a in range(-radius, radius + 1):
            value = scale * w * a
            z = (2 * value + p) // (2 * p)
            row.append((a, a * a, z, value - p * z))
        rows.append(row)
    return rows


def successors(state, row, budget, scale):
    cost, t = state
    for a, price, z, err in row:
        if cost + price <= budget:
            yield a, err, (cost + price, (t + z) % scale)


def intersects(lo, hi, p, start, length):
    # The first covered integer >= lo is lo itself or the next left endpoint.
    return (lo - start) % p < length or lo + (start - lo) % p <= hi


class StateCap(Exception):
    def __init__(self, kind, scale, layer, count):
        super().__init__(f"{kind} cap at scale {scale}, layer {layer}, count {count}")
        self.kind, self.scale, self.layer, self.count = kind, scale, layer, count


def live_pass(steps, p, start, length, budget, scale, old, exact,
              generated_cap=None, live_cap=None, prefix_ok=None):
    ranges = [{(0, 0): (0, 0)}]
    for i, row in enumerate(steps, 1):
        guard = None
        if old is not None:
            guard = set()
            for cost, t in old[i]:
                radius = min(cost, i)
                guard.update((cost, (2*t + delta) % scale)
                             for delta in range(-radius, radius + 1))
        nxt = {}
        for state, (lo, hi) in ranges[-1].items():
            for _, err, dest in successors(state, row, budget, scale):
                if prefix_ok is not None and not prefix_ok(i, dest[0]):
                    continue
                if guard is not None and dest not in guard:
                    continue
                low, high = lo + err, hi + err
                if dest in nxt:
                    low = min(low, nxt[dest][0])
                    high = max(high, nxt[dest][1])
                nxt[dest] = (low, high)
                if generated_cap is not None and len(nxt) > generated_cap:
                    raise StateCap("generated", scale, i, len(nxt))
        ranges.append(nxt)
    live = [set() for _ in ranges]
    for (cost, t), (lo, hi) in ranges[-1].items():
        if exact and cost != budget:
            continue
        low, high = (p*t + lo) // scale, (p*t + hi) // scale
        if intersects(low, high, p, start, length):
            live[-1].add((cost, t))
            if live_cap is not None and len(live[-1]) > live_cap:
                raise StateCap("live", scale, len(steps), len(live[-1]))
    for i in reversed(range(len(steps))):
        for state in ranges[i]:
            if any(dest in live[i+1] for _, _, dest in
                   successors(state, steps[i], budget, scale)):
                live[i].add(state)
                if live_cap is not None and len(live[i]) > live_cap:
                    raise StateCap("live", scale, i, len(live[i]))
    return live, max(map(len, ranges))


def interval_basis(weights, p, start, length, budget, observe, field, exact=True,
                   generated_cap=None, live_cap=None, prefix_ok=None):
    """Return independent actual words and charged coarse-state diagnostics.

    At scale Q the partial error is E=Q W-p sum(z_i). A true path's new
    rounded residue at 2Q is within its number of nonzeros of twice the
    old residue. The guards are necessary only; new paths are checked again.
    """
    if p < 2 or not 1 <= length <= p or budget < 0:
        raise ValueError("invalid modulus, interval length or energy budget")
    n = len(weights)
    start %= p
    live = None
    scale = 1
    stats = dict(passes=0, max_generated=0, max_live=0,
                 final_scale=0, final_terminal_states=0, basis_extensions=0)
    while True:
        steps = digit_steps(weights, p, budget, scale)
        live, peak = live_pass(steps, p, start, length, budget, scale, live, exact,
                               generated_cap, live_cap, prefix_ok)
        stats.update(passes=stats["passes"] + 1, final_scale=scale,
                     max_generated=max(stats["max_generated"], peak),
                     max_live=max(stats["max_live"], max(map(len, live))),
                     final_terminal_states=len(live[-1]))
        if not live[0]:
            return [], stats
        if scale * length >= 4 * min(budget, n) * p:
            break
        scale *= 2

    # Within one residue cell the ordered greedy bases cover all prefixes
    # and suffixes of the attainable E order under subsequent linear maps.
    states = {(0, 0): [(0, ())]}
    for i, row in enumerate(steps):
        buckets = defaultdict(list)
        for state, records in states.items():
            for a, err, dest in successors(state, row, budget, scale):
                if dest in live[i+1]:
                    buckets[dest].extend((e + err, w + (a,)) for e, w in records)
                    stats["basis_extensions"] += len(records)
        states = {}
        for dest, records in buckets.items():
            records.sort()
            low = independent(records, observe, field)
            high = independent(reversed(records), observe, field)
            states[dest] = list(dict.fromkeys(low + high))

    kept = []
    for (_, t), records in states.items():
        for e, w in records:
            value, remainder = divmod(p*t + e, scale)
            assert not remainder
            if (value - start) % p < length:
                kept.append((e, w))
    return [w for _, w in independent(kept, observe, field)], stats


def moments(weights, marks, degree, field):
    def observe(word):
        value = sum(a*b for a, b in zip(word, weights)) % field
        values = [1] + [sum(a*b for a, b in zip(word, row)) % field for row in marks]
        powers = [pow(value, k, field) for k in range(degree+1)]
        return tuple(s*t % field for s in values for t in powers)
    return observe


def brute_words(n, budget, exact):
    def visit(prefix, left):
        if len(prefix) == n:
            if not exact or not left:
                yield prefix
            return
        for a in range(-isqrt(left), isqrt(left)+1):
            yield from visit(prefix + (a,), left-a*a)
    return visit((), budget)


def direct_rank(matrix, field):
    # Independent dense elimination on an uncompressed list of observations.
    rows = [list(v % field for v in row) for row in matrix]
    rank = 0
    for j in range(len(rows[0]) if rows else 0):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inv = pow(rows[rank][j], -1, field)
        for i in range(rank+1, len(rows)):
            f = rows[i][j] * inv % field
            if f:
                rows[i] = [(a-f*b) % field for a, b in zip(rows[i], rows[rank])]
        rank += 1
    return rank


def audit(weights, p, start, length, budget, observe, field, exact):
    witnesses, stats = interval_basis(weights, p, start, length, budget, observe,
                                      field, exact)
    hits = [w for w in brute_words(len(weights), budget, exact)
            if (sum(a*b for a, b in zip(w, weights))-start) % p < length]
    assert set(witnesses).issubset(set(hits))
    rank = direct_rank(map(observe, hits), field)
    assert len(witnesses) == rank == direct_rank(map(observe, witnesses), field)
    return len(hits), rank, stats


def main():
    rng = Random(1073)
    for i in range(112):
        n, p, field = rng.randrange(1, 7), rng.choice((7, 17, 97)), rng.choice((2, 5, 101))
        weights = [rng.randrange(-p, p+1) for _ in range(n)]
        marks = [[rng.randrange(field) for _ in range(n)] for _ in range(2)]
        observe = moments(weights, marks, i % 4, field)
        length = rng.choice((1, p, p-1, rng.randrange(1, p+1)))
        audit(weights, p, rng.randrange(p), length, rng.randrange(8), observe,
              field, bool(i % 2))
    print("112 random shell/ball span checks passed")
    # One exact-energy terminal cell has E at -Q, 0 and Q. Only its two tails pass.
    obs = moments((1, 0), ((1, 0), (0, 1)), 0, 5)
    assert audit((1, 0), 97, 1, 96, 1, obs, 5, True)[:2] == (2, 2)
    print("two-sided terminal acceptance checked")

    n, p, omega = 32, 79228162514264337593544297601, 10036722331269305444635444603
    assert pow(omega, n, p) == p-1
    weights = [13 * pow(omega, 2*i, p) % p for i in range(n//2)]
    marks = [[(i+1)**2 for i in range(n//2)], [(-2)**i for i in range(n//2)]]
    observe = moments(weights, marks, 2, p)
    # A fixed top-of-circle interval and a planted-key stress test near full precision.
    for start, length, budget in [(p - p//512, p//512, 3),
                                  (weights[0]+weights[1]-3, 7, 2)]:
        size, rank, stats = audit(weights, p, start, length, budget, observe, p, True)
        assert size > 0
        print(f"native n={n} p={p} width={length} energy={budget}",
              f"words={size} rank={rank} {stats}")

    weights = [2**i for i in range(16)]
    observe = moments(weights, [[int(i == j) for i in range(16)] for j in range(16)],
                      0, 65537)
    size, rank, stats = audit(weights, 65537, 0, 1, 5, observe, 65537, True)
    assert size == 32 and rank == 16
    print(f"native singleton n=16 p=65537 energy=5 words={size} rank={rank} {stats}")


if __name__ == "__main__":
    main()
