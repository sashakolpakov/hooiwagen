"""Find exact gaps around requested shifts using the actual quarter tapes."""

import argparse
import heapq
import random
import re
from bisect import bisect_left, bisect_right
from math import isqrt, prod

import pivot_packed_target_bins as packed
import pivot_quarter_target_tree as base

SIGNS = packed.SIGNS
ACTIVE_BYTES = re.compile(rb"[^\x00]+")


def reflect_bits(mask, modulus):
    byte_count = (modulus + 7) // 8
    data = mask.to_bytes(byte_count, "little").translate(packed.REVERSE_BYTES)
    reversed_bits = int.from_bytes(data, "big") >> (8 * byte_count - modulus)
    return packed.rotate(reversed_bits, 1, modulus)


def positions_in(index, residue, view):
    positions = index.positions.get(residue, ())
    lo = bisect_left(positions, view[0])
    hi = bisect_left(positions, view[1], lo)
    return positions, lo, hi


def allowed_neighbors(tape, view, wanted, positions):
    """Return (maybe-hit, strict predecessor, strict successor) in a residue view."""
    keys = tape.keys
    idx = bisect_left(keys, wanted, *view)
    if positions is None:
        lo, hi = view
        if idx < hi and keys[idx] == wanted:
            return wanted, None, None
        return (
            None,
            keys[idx - 1] if idx > lo else None,
            keys[idx] if idx < hi else None,
        )
    local, lo, hi = positions
    insertion = bisect_left(local, idx, lo, hi)
    v = keys[local[insertion]] if insertion < hi else None
    if v == wanted:
        return v, None, None
    return None, keys[local[insertion - 1]] if insertion > lo else None, v


def residue_indexes(tapes, modulus, work, budget):
    indexes = []
    for tape in tapes:
        if not hasattr(tape, "residue_indexes"):
            tape.residue_indexes = {}
        if modulus not in tape.residue_indexes:
            tape.residue_indexes[modulus] = packed.ResidueIndex(
                tape, modulus, work, budget
            )
        indexes.append(tape.residue_indexes[modulus])
    return indexes


class GapOracle:
    def __init__(self, tapes, views, demand, modulus, work, budget):
        self.tapes, self.views, self.demand = tapes, views, demand
        self.modulus, self.work, self.budget = modulus, work, budget
        self.scan, self.other = sorted(
            set(range(3)) - {demand}, key=lambda j: base.count(views[j])
        )
        if modulus > 1:
            self.indexes = residue_indexes(tapes, modulus, work, budget)
            self.masks = tuple(index.mask(v) for index, v in zip(self.indexes, views))
            packed.charge(work, "gap range masks", 3, budget)
            s, o = self.scan, self.other
            self.signed_other = self.masks[o]
            if SIGNS[s] == SIGNS[o]:
                self.signed_other = reflect_bits(self.signed_other, modulus)

    def demand_groups(self):
        view = self.views[self.demand]
        if self.modulus == 1:
            return [(0, range(*view), 0, base.count(view))]
        output = []
        mask = self.masks[self.demand]
        while mask:
            low = mask & -mask
            r = low.bit_length() - 1
            base.need(self.work, "gap demand residue groups", self.budget)
            output.append((r, *positions_in(self.indexes[self.demand], r, view)))
            mask -= low
        return output

    def compatible_scan_rows(self, residue):
        """Prepare only occupied scan classes which can give a pair in this demand class."""
        s, o = self.scan, self.other
        if self.modulus == 1:
            return [(range(*self.views[s]), 0, base.count(self.views[s]), None)]
        base.need(self.work, "gap shifted mask tests", self.budget)
        shift = -SIGNS[s] * SIGNS[self.demand] * residue
        mask = self.masks[s] & packed.rotate(self.signed_other, shift, self.modulus)
        output = []
        while mask:
            bit = mask & -mask
            base.need(self.work, "gap compatible residue rows", self.budget)
            r = bit.bit_length() - 1
            other_residue = -SIGNS[o] * (SIGNS[self.demand] * residue + SIGNS[s] * r)
            left = positions_in(self.indexes[s], r, self.views[s])
            right = positions_in(
                self.indexes[o], other_residue % self.modulus, self.views[o]
            )
            assert left[1] < left[2] and right[1] < right[2]
            output.append((*left, right))
            mask -= bit
        return output

    def neighbors(self, target, rows):
        a, b, c = self.demand, self.scan, self.other
        lower = upper = None
        for positions, lo, hi, reflected in rows:
            for k in range(lo, hi):
                v = self.tapes[b].keys[positions[k]]
                required = -SIGNS[c] * (SIGNS[a] * target + SIGNS[b] * v)
                base.need(self.work, "gap shifted predecessor calls", self.budget)
                hit, left, right = allowed_neighbors(
                    self.tapes[c], self.views[c], required, reflected
                )
                if hit is not None:
                    result = [None] * 3
                    result[a], result[b], result[c] = target, v, hit
                    return result, None, None
                if SIGNS[a] == SIGNS[c]:
                    left, right = right, left
                if left is not None:
                    lower_value = -SIGNS[a] * (SIGNS[b] * v + SIGNS[c] * left)
                    lower = lower_value if lower is None else max(lower, lower_value)
                if right is not None:
                    upper_value = -SIGNS[a] * (SIGNS[b] * v + SIGNS[c] * right)
                    upper = upper_value if upper is None else min(upper, upper_value)
        assert (lower is None or lower < target) and (upper is None or target < upper)
        return None, lower, upper

    def decide(self, probe_cap=None):
        """Return (witness, number of excluded actual requests, completeness)."""
        demand = self.demand
        tape, view = self.tapes[demand], self.views[demand]
        probes = excluded = 0
        for residue, positions, start, stop in self.demand_groups():
            rows = self.compatible_scan_rows(residue)
            if not rows:
                self.work["largest certified gap"] = max(
                    self.work["largest certified gap"], stop - start
                )
                excluded += stop - start
                self.work["gap rejected requests"] += stop - start
                continue
            while start < stop:
                if probe_cap is not None and probes >= probe_cap:
                    return None, excluded, False
                base.need(self.work, "gap openings", self.budget)
                probes += 1
                key = tape.keys[positions[start]]
                hit, _, upper = self.neighbors(key, rows)
                if hit is not None:
                    return hit, excluded, True
                if upper is None:
                    until = stop
                else:
                    until = bisect_left(
                        positions, bisect_left(tape.keys, upper, *view), start + 1, stop
                    )
                excluded += until - start
                self.work["largest certified gap"] = max(
                    self.work["largest certified gap"], until - start
                )
                self.work["gap rejected requests"] += until - start
                start = until
        assert excluded == base.count(view)
        return None, excluded, True


class LiveLane:
    def __init__(self, positions):
        self.positions = positions
        self.count = len(positions)
        self.tree = [0] + [j & -j for j in range(1, self.count + 1)]

    def prefix(self, end):
        out = 0
        while end:
            out += self.tree[end]
            end -= end & -end
        return out

    def select(self, rank):
        assert 0 < rank <= self.count
        idx = 0
        step = 1 << (len(self.positions).bit_length() - 1)
        while step:
            nxt = idx + step
            if nxt < len(self.tree) and self.tree[nxt] < rank:
                idx = nxt
                rank -= self.tree[nxt]
            step //= 2
        return self.positions[idx]

    def discard(self, local):
        assert self.prefix(local + 1) > self.prefix(local)
        self.count -= 1
        idx = local + 1
        while idx < len(self.tree):
            self.tree[idx] -= 1
            idx += idx & -idx


class ActiveGauge:
    def __init__(self, oracle):
        self.oracle = oracle
        self.lanes, self.location, self.row_cache = {}, {}, {}
        for residue, positions, start, stop in oracle.demand_groups():
            physical = positions[start:stop]
            packed.charge(
                oracle.work, "gap live rank slots", len(physical), oracle.budget
            )
            self.lanes[residue] = LiveLane(physical)
            self.location.update((idx, (residue, j)) for j, idx in enumerate(physical))
        self.heap = [(-row.count, r) for r, row in self.lanes.items()]
        heapq.heapify(self.heap)

    def remove(self, position):
        residue, local = self.location[position]
        lane = self.lanes[residue]
        lane.discard(local)
        heapq.heappush(self.heap, (-lane.count, residue))
        base.need(self.oracle.work, "gap live deletions", self.oracle.budget)

    def large_lanes(self, threshold):
        rows = []
        while self.heap and -self.heap[0][0] >= threshold:
            count, residue = heapq.heappop(self.heap)
            base.need(self.oracle.work, "gap live heap reads", self.oracle.budget)
            if -count == self.lanes[residue].count:
                rows.append((count, residue))
        for item in rows:
            heapq.heappush(self.heap, item)
        return [residue for _, residue in rows]

    def find(self, threshold):
        oracle = self.oracle
        demand = oracle.demand
        tape, view = oracle.tapes[demand], oracle.views[demand]
        for residue in self.large_lanes(threshold):
            lane = self.lanes[residue]
            if residue not in self.row_cache:
                self.row_cache[residue] = oracle.compatible_scan_rows(residue)
            rows = self.row_cache[residue]
            for rank in range(threshold, lane.count + 1, threshold):
                base.need(oracle.work, "gap quantile probes", oracle.budget)
                target = tape.keys[lane.select(rank)]
                hit, low, high = oracle.neighbors(target, rows)
                if hit is not None:
                    return hit, ()
                first = 0 if low is None else bisect_right(tape.keys, low, *view)
                last = view[1] if high is None else bisect_left(tape.keys, high, *view)
                a, b = (
                    lane.prefix(bisect_left(lane.positions, i)) for i in (first, last)
                )
                if b - a >= threshold:
                    return None, [lane.select(j) for j in range(a + 1, b + 1)]
        return None, ()


def covering_join(tapes, views, demand, moduli, work, budget):
    """Adaptively select whole negative gaps from a fixed input bank."""
    if not moduli:
        raise ValueError("The gap cover needs at least one modulus.")
    bank = [
        ActiveGauge(GapOracle(tapes, views, demand, q, work, budget)) for q in moduli
    ]
    remaining, trial = base.count(views[demand]), 1
    while remaining:
        threshold = max(1, remaining // trial)
        for gauge in bank:
            hit, dead = gauge.find(threshold)
            if hit is not None:
                return hit
            if dead:
                for i in dead:
                    for row in bank:
                        row.remove(i)
                work["gap bulk removed requests"] += len(dead)
                remaining -= len(dead)
                break
        else:
            assert threshold > 1
            trial *= 2
            base.need(work, "gap certified flat rounds", budget)
    return None


def bulk_rotations(tapes, views, demand, modulus, work, budget, rounding=None):
    """Test all shifts on one fixed box with two packed occupancy masks."""
    j, k = sorted(set(range(3)) - {demand}, key=lambda t: base.count(views[t]))
    byte_count = (modulus + 7) // 8
    word_count = (modulus + 63) // 64
    channels = []
    masks = []
    ambient, scalar = rounding or (modulus, 1)
    assert scalar % 2 and 4 <= modulus <= ambient
    carries = (0, -1, -2) if rounding else (0,)

    def pack_value(x):
        return (scalar * x % ambient) * modulus // ambient

    for row, sign in ((j, 1), (k, -1)):
        packed.charge(work, "bulk input entries", base.count(views[row]), budget)
        packed.charge(work, "bulk mask storage words", word_count, budget)
        groups = {}
        data = bytearray(byte_count)
        for x in tapes[row].keys[slice(*views[row])]:
            r = sign * pack_value(SIGNS[row] * x) % modulus
            groups.setdefault(r, []).append(x)
            data[r // 8] |= 1 << (r % 8)
        masks.append(int.from_bytes(data, "little"))
        channels.append(groups)
    left, right = masks
    if rounding:
        packed.charge(work, "bulk merged carry mask words", 6 * word_count, budget)
        right |= packed.rotate(right, -1, modulus) | packed.rotate(right, -2, modulus)
    doubled = right | (right << modulus)
    c, d = channels
    for a in tapes[demand].keys[slice(*views[demand])]:
        shift = -pack_value(SIGNS[demand] * a) % modulus
        packed.charge(work, "bulk rotated mask words", 3 * word_count, budget)
        common = ((doubled >> (modulus - shift)) & left).to_bytes(byte_count, "little")
        for block in ACTIVE_BYTES.finditer(common):
            for b in range(*block.span()):
                bits = common[b]
                while bits:
                    low = bits & -bits
                    r = 8 * b + low.bit_length() - 1
                    base.need(work, "bulk matched residue rows", budget)
                    x = c[r]
                    for carry in carries:
                        y = d.get((r - shift - carry) % modulus)
                        if y is None:
                            continue
                        if len(x) <= len(y):
                            i1, i2, values = j, k, x
                        else:
                            i1, i2, values = k, j, y
                        for u in values:
                            base.need(work, "bulk exact point tests", budget)
                            v = -(SIGNS[demand] * a + SIGNS[i1] * u) * SIGNS[i2]
                            if tapes[i2].owns(v, views[i2]):
                                result = [None] * 3
                                result[demand], result[i1], result[i2] = a, u, v
                                return result
                    bits -= low
    return None


def raw_ambient(tapes, views):
    hulls = [row.hull(v) for row, v in zip(tapes, views)]
    height = max(abs(hulls[0][a] + hulls[1][a] - hulls[2][1 - a]) for a in (0, 1))
    return max(4, 1 << (2 * height).bit_length())


def bulk_quote(sizes, demand):
    a = sizes[demand]
    b, c = (sizes[j] for j in range(3) if j != demand)
    ideal = max(64, isqrt(64 * b * c // 2))
    low = 1 << (ideal.bit_length() - 1)
    return min(
        (3 * a * q // 64 + 2 * a * b * c // q + b + c, q, demand)
        for q in (low, 2 * low)
    )


def gap_three_way(tapes, budget, work, threshold, plain=False, view=None, mode="leaf"):
    if plain or any(not row.keys for row in tapes):
        return packed.packed_three_way(tapes, budget, work, threshold, plain, view)
    initial = tuple((0, len(row.keys)) for row in tapes)
    if view is not None:
        initial = (view, *initial[1:])

    def visit(box, eligible=False):
        sizes = [base.count(v) for v in box]
        quote = base.pair_quote(box)
        if mode == "bulk" and eligible and quote >= 30_000:
            predicted, modulus, demand = min(bulk_quote(sizes, j) for j in range(3))
            if modulus <= 1 << 16 and predicted < quote:
                return bulk_rotations(tapes, box, demand, modulus, work, budget)
        if mode == "root" and eligible and min(sizes) >= 4 and quote >= threshold * 8:
            demand = max(range(3), key=lambda j: sizes[j])
            oracle = GapOracle(tapes, box, demand, 64, work, budget)
            hit, _, done = oracle.decide(probe_cap=4)
            if done:
                return hit
        if quote <= threshold:
            a, b, k = sorted(range(3), key=lambda j: sizes[j])
            if mode == "leaf" and sizes[b] >= 15 and sizes[k] <= 1365:
                oracle = GapOracle(tapes, box, a, 4096, work, budget)
                hit, _, exact = oracle.decide()
                assert exact
                return hit
            hulls = [row.hull(v) for row, v in zip(tapes, box)]
            return packed.corridor_check(tapes, box, hulls, (a, b, k), work, budget)

        options = []
        for j, (a, b) in enumerate(box):
            if b - a < 2:
                continue
            midpoint = (a + b) // 2
            children = []
            for piece in ((a, midpoint), (midpoint, b)):
                if child := base.narrow(
                    tapes, box[:j] + (piece,) + box[j + 1 :], work, budget
                ):
                    children.append(child)
            options.append((sum(map(base.pair_quote, children)), j, children))
        _, _, branches = min(options, key=lambda z: z[:2])
        for child in sorted(branches, key=base.pair_quote):
            if hit := visit(child):
                return hit
        return None

    root = base.narrow(tapes, initial, work, budget)
    return None if root is None else visit(root, eligible=True)


def controls():
    rng = random.Random(3519)
    for _ in range(500):
        tapes = tuple(
            base.Tape(dict.fromkeys(rng.sample(range(-125, 126), rng.randrange(1, 25))))
            for _ in range(3)
        )
        views = []
        for row in tapes:
            a = rng.randrange(len(row.keys))
            views.append((a, rng.randrange(a + 1, len(row.keys) + 1)))
        values = [row.keys[slice(*v)] for row, v in zip(tapes, views)]
        present = any(
            a + b == c for a in values[0] for b in values[1] for c in values[2]
        )
        for demand in range(3):
            for modulus in (1, 9, 64):
                work = base.Counter()
                oracle = GapOracle(tapes, views, demand, modulus, work, 1 << 24)
                for group, positions, start, stop in oracle.demand_groups():
                    rows = oracle.compatible_scan_rows(group)
                    source = {
                        -(SIGNS[oracle.scan] * a + SIGNS[oracle.other] * b)
                        * SIGNS[demand]
                        for a in values[oracle.scan]
                        for b in values[oracle.other]
                    }
                    source = sorted(z for z in source if z % modulus == group)
                    for i in range(start, stop):
                        z = tapes[demand].keys[positions[i]]
                        hit, low, high = oracle.neighbors(z, rows)
                        assert bool(hit) == (z in source)
                        if not hit:
                            assert low == max(
                                (q for q in source if q < z), default=None
                            )
                            assert high == min(
                                (q for q in source if q > z), default=None
                            )
                hit, excluded, complete = oracle.decide()
                assert complete and bool(hit) == present
                if not hit:
                    assert excluded == len(values[demand])
                else:
                    a, b, c = hit
                    assert a + b == c
            result = covering_join(
                tapes, views, demand, (8, 9), base.Counter(), 1 << 24
            )
            assert bool(result) == present
            rotated = bulk_rotations(tapes, views, demand, 128, base.Counter(), 1 << 24)
            assert bool(rotated) == present
            ambient = raw_ambient(tapes, views)
            multiplier = rng.randrange(1, ambient, 2)
            rounded = bulk_rotations(
                tapes,
                views,
                demand,
                min(64, ambient),
                base.Counter(),
                1 << 24,
                (ambient, multiplier),
            )
            assert bool(rounded) == present
    print(
        "Verified 500 random clipped controls at each of three moduli and orientations."
    )

    step = 1 << 125
    count = 5_000
    tapes = (
        base.Tape(dict.fromkeys(i * step for i in range(count))),
        base.Tape(dict.fromkeys(i * step for i in range(count))),
        base.Tape(dict.fromkeys(count * step + i for i in range(1, count + 1))),
    )
    views = tuple((0, len(row.keys)) for row in tapes)
    work = base.Counter()
    hit, excluded, complete = GapOracle(tapes, views, 2, 1, work, 1 << 30).decide()
    assert complete and hit is None and excluded == count
    print(
        "125-bit gap control",
        "pair quote",
        prod(map(base.count, views[:2])),
        dict(work),
    )

    q, r = 64, 125
    period = q * r
    n = 300
    head = [period * j for j in range(n)]
    demands = [i for i in range(period) if (i % q, i % r) in ((0, 1), (1, 0))]
    tapes = tuple(
        base.Tape(dict.fromkeys(keys))
        for keys in (
            head + [1],
            [x + 1 for x in head],
            [x + a for x in head for a in demands],
        )
    )
    views = tuple((0, len(row.keys)) for row in tapes)
    assert base.narrow(tapes, views, base.Counter(), 1 << 30)
    for modulus in (q, r):
        work = base.Counter()
        hit, excluded, complete = GapOracle(
            tapes, views, 2, modulus, work, 1 << 30
        ).decide()
        assert (
            complete and hit is None and excluded == 2 * n and work["gap openings"] == n
        )
        print(f"Single modulus {modulus}", dict(work))
    work = base.Counter()
    assert covering_join(tapes, views, 2, (q, r), work, 1 << 30) is None
    assert (
        work["gap bulk removed requests"] == 2 * n and work["gap quantile probes"] <= 4
    )
    print("Mixed gauge cover", dict(work))

    modulus, n = 8192, 1000
    stride = modulus * ((1 << 40) + 1)
    first = [j * stride for j in range(n)]
    tapes = tuple(
        base.Tape(dict.fromkeys(keys))
        for keys in (first, first + [1], [x + modulus for x in first])
    )
    views = tuple((0, len(row.keys)) for row in tapes)
    ambient = raw_ambient(tapes, views)
    multiplier = random.Random(1153).randrange(1, ambient, 2)
    for rounding in (None, (ambient, multiplier)):
        work = base.Counter()
        assert bulk_rotations(tapes, views, 2, modulus, work, 1 << 30, rounding) is None
        print("Aligned residue control", bool(rounding), dict(work))


def native_profile(fixture, grade, budget):
    n, p, root = fixture
    powers = tuple(pow(root, j, p) for j in range(n))
    work = base.Counter()
    bank = base.QuarterBank(n, p, powers, powers[n // 2], work)
    largest = 0, None, None

    def capture(tapes, budget, work, threshold, plain=False, view=None):
        nonlocal largest
        views = tuple((0, len(row.keys)) for row in tapes)
        if view is not None:
            views = (view, *views[1:])
        narrowed = base.narrow(tapes, views, work, budget)
        if narrowed is not None and base.pair_quote(narrowed) > largest[0]:
            largest = base.pair_quote(narrowed), tapes, narrowed

    base.three_way = capture
    search = base.Counter()
    base.solve_grade(bank, p, n, powers[n // 2], grade, budget, search, 96, False)
    quote, tapes, views = largest
    if not quote:
        print("No nonempty raw request box")
        return
    print(
        "Raw box by largest input pair quote",
        quote,
        [base.count(v) for v in views],
        dict(search),
        flush=True,
    )
    for q in (1, 64, 4096):
        measure = base.Counter()
        try:
            hit, count, done = GapOracle(tapes, views, 2, q, measure, budget).decide()
        except base.Budget:
            print(f"modulus={q} refused", dict(measure), flush=True)
        else:
            print(
                f"modulus={q} exact={done} found={bool(hit)} rejected={count}",
                dict(measure),
                flush=True,
            )
    sizes = [base.count(v) for v in views]
    predicted, modulus, demand = min(bulk_quote(sizes, j) for j in range(3))
    measure = base.Counter()
    hit = bulk_rotations(tapes, views, demand, modulus, measure, budget)
    print(
        "Bulk rotated mask",
        predicted,
        modulus,
        demand,
        bool(hit),
        dict(measure),
        flush=True,
    )
    ambient = raw_ambient(tapes, views)
    modulus = min(modulus, ambient)
    for seed in (1153, 3217, 641):
        multiplier = random.Random(seed).randrange(1, ambient, 2)
        measure = base.Counter()
        hit = bulk_rotations(
            tapes, views, demand, modulus, measure, budget, (ambient, multiplier)
        )
        print(
            "Rounded bulk mask",
            seed,
            ambient,
            modulus,
            bool(hit),
            dict(measure),
            flush=True,
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--fixture", choices=packed.FIXTURES)
    cli.add_argument("--cap", type=int)
    cli.add_argument("--threshold", type=int, default=96)
    cli.add_argument("--through", action="store_true")
    cli.add_argument("--budget", type=int, default=7_000_000)
    cli.add_argument("--mode", choices=("root", "leaf", "bulk"), default="leaf")
    cli.add_argument("--profile", action="store_true")
    args = cli.parse_args()
    if args.fixture is None:
        controls()
    elif args.profile:
        if args.cap is None:
            cli.error("The raw profile needs one grade from --cap.")
        native_profile(packed.FIXTURES[args.fixture], args.cap, args.budget)
    else:

        def run(tapes, budget, work, threshold, plain=False, view=None):
            return gap_three_way(tapes, budget, work, threshold, plain, view, args.mode)

        base.three_way = run
        base.replay(
            *packed.FIXTURES[args.fixture],
            args.cap,
            args.through,
            args.budget,
            args.threshold,
            False,
            None,
            False,
        )
