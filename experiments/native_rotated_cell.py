"""Find a native relation from several disjoint rotations of one priced conductor block.

The fixtures enumerate the inside words only to supply the physical lift oracle.
They price a bounded menu of progression strides and modular steps. Each start
is chosen from the supplied table. No candidate minimum or known start is used.
"""

from dataclasses import dataclass
from itertools import combinations, product
from math import gcd, isqrt

from native_coarse_interval import brute_words


def energy(word):
    return sum(v * v for v in word)


def difference(left, right):
    return tuple(a - b for a, b in zip(left, right))


def rotate(word, step):
    n = len(word)
    if not 0 <= step < n:
        raise ValueError("rotation outside coefficient cycle")
    return tuple(-word[j - step] if j < step else word[j - step] for j in range(n))


def centered(value, p):
    return (value + p // 2) % p - p // 2


@dataclass(frozen=True)
class Hull:
    lo: int
    hi: int
    step: int

    def shifted(self, value):
        return Hull(self.lo + value, self.hi + value, self.step)

    def union(self, other):
        return Hull(min(self.lo, other.lo), max(self.hi, other.hi),
                    gcd(self.step, other.step, self.lo - other.lo))

    def contains(self, value):
        return self.lo <= value <= self.hi and (not self.step or (value - self.lo) % self.step == 0)


def exterior_hull(weights, budget):
    """The interval and exact difference gcd at the complementary energy."""
    layer = {0: Hull(0, 0, 0)}
    for w in weights:
        nxt = {}
        for used, hull in layer.items():
            radius = isqrt(budget - used)
            for x in range(-radius, radius + 1):
                e = used + x * x
                candidate = hull.shifted(w * x)
                nxt[e] = nxt[e].union(candidate) if e in nxt else candidate
        layer = nxt
    return layer.get(budget)


@dataclass
class Block:
    n: int
    prime: int
    root: int
    conductor_index: int
    energy: int
    lifts: dict
    multiplicities: dict


def make_block(n, p, omega, conductor_index, coset, block_energy, total_energy, target):
    if not 0 <= coset < conductor_index <= n or n % conductor_index:
        raise ValueError("invalid conductor block")
    if n & (n - 1) or pow(omega, n, p) != p - 1:
        raise ValueError("power-of-two dimension and a root of order 2n required")
    if block_energy < 0 or total_energy < block_energy:
        raise ValueError("invalid energies")
    weights = [centered(pow(omega, j, p), p) for j in range(n)]
    positions = tuple(range(coset, n, conductor_index))
    outside = exterior_hull([w for j, w in enumerate(weights) if j % conductor_index != coset],
                            total_energy - block_energy)
    lifts, multiplicities = {}, {}
    if outside:
        for x in brute_words(len(positions), block_energy, True):
            raw = sum(weights[j] * v for j, v in zip(positions, x))
            if outside.contains(target - raw):
                word = [0] * n
                for j, v in zip(positions, x):
                    word[j] = v
                lifts.setdefault(raw, tuple(word))
                multiplicities[raw] = multiplicities.get(raw, 0) + 1
    return Block(n, p, omega, conductor_index, block_energy, lifts, multiplicities)


@dataclass(frozen=True)
class Result:
    word: tuple
    method: str
    progression_start: int
    progression_stride: int
    rotations: tuple
    step: tuple
    starts: tuple
    run_length: int
    pair: tuple
    shared_residue: int


def composite(block, section, rotations, start, step, index):
    pieces = [rotate(section[j + index * a], s) for s, j, a in zip(rotations, start, step)]
    word = tuple(sum(column) for column in zip(*pieces))
    assert energy(word) == len(rotations) * block.energy
    return word


def check_candidate(block, base, stride, rotations, section, starts, step, indices, method):
    length = len(indices)
    first = composite(block, section, rotations, starts, step, indices[0])
    residue = sum(v * pow(block.root, j, block.prime) for j, v in enumerate(first)) % block.prime
    words = [first]
    for i in indices[1:]:
        word = composite(block, section, rotations, starts, step, i)
        assert sum(v * pow(block.root, j, block.prime) for j, v in enumerate(word)) % block.prime == residue
        words.append(word)
    assert len(set(words)) == length
    threshold = 2 * len(rotations) * block.energy
    for i, j in combinations(range(length), 2):
        delta = difference(words[i], words[j])
        if 0 < energy(delta) <= threshold:
            assert sum(v * pow(block.root, k, block.prime) for k, v in enumerate(delta)) % block.prime == 0
            return Result(delta, method, base, stride, rotations, step, starts, length,
                          (indices[i], indices[j]), residue)
    return None


def longest_run(section, step):
    """Start and length of a directed run; missing grid points terminate it."""
    best = (0, 0)
    for j in sorted(section):
        if j - step in section:
            continue
        end = j
        while end + step in section:
            end += step
        length = (end - j) // step + 1
        if length > best[1]:
            best = (j, length)
    return best


def short_runs(section, step):
    """Best pair of physical lifts whose progression indices differ by step."""
    candidates = ((energy(difference(section[j + step], word)), j)
                  for j, word in section.items() if j + step in section)
    return min(candidates, default=None)


def search(block, rotations, stride_cap, step_cap, *, long_only=False):
    """The step and stride boxes are charged; an empty return is inconclusive."""
    rotations = tuple(rotations)
    if not rotations or len(set(rotations)) != len(rotations) or any(
            not 0 <= s < block.conductor_index for s in rotations):
        raise ValueError("rotations must lie in distinct block cosets")
    t = len(rotations)
    if t < 2:
        raise ValueError("at least two rotations required")
    threshold = 2 * t * block.energy
    # Search nonzero entries only. A zero entry would add a constant disjoint
    # summand to every V and may be omitted from the move.
    entries = tuple(a for a in range(-step_cap, step_cap + 1) if a)
    slopes = [a for a in product(entries, repeat=t) if a[0] > 0
              and sum(v * pow(block.root, s, block.prime) for s, v in zip(rotations, a)) % block.prime == 0]
    slopes.sort(key=lambda a: (sum(abs(v) for v in a), a))
    for stride in range(1, stride_cap + 1):
        if gcd(stride, block.prime) != 1:
            continue
        classes = {}
        for raw, word in block.lifts.items():
            classes.setdefault(raw % stride, {})[raw] = word
        for raw_class in classes.values():
            base = min(raw_class)
            section = {(w - base) // stride: word for w, word in raw_class.items()}
            for step in slopes:
                runs = [longest_run(section, v) for v in step]
                length = min(length for _, length in runs)
                if length > threshold + 1:
                    starts = tuple(j for j, _ in runs)
                    hit = check_candidate(block, base, stride, rotations, section, starts, step,
                                          range(threshold + 2), "long-run guarantee")
                    assert hit is not None
                    return hit
                if long_only:
                    continue
                pairs = [short_runs(section, v) for v in step]
                if all(pair is not None for pair in pairs) and sum(pair[0] for pair in pairs) <= threshold:
                    starts = tuple(pair[1] for pair in pairs)
                    hit = check_candidate(block, base, stride, rotations, section, starts, step,
                                          range(2), "separable two-sample price")
                    assert hit is not None
                    return hit
    return None


@dataclass(frozen=True)
class Progression:
    first: int
    stride: int
    size: int

    @property
    def last(self):
        return self.first + self.stride * (self.size - 1)

    def contains(self, raw):
        return self.first <= raw <= self.last and (raw - self.first) % self.stride == 0


def integer_roots(coeffs, lo, hi):
    """Locate integral roots on [lo,hi], with cost in bit length, not hi-lo."""
    while coeffs and coeffs[-1] == 0:
        coeffs.pop()
    if len(coeffs) <= 1:
        return []
    if len(coeffs) == 2:
        x, residue = divmod(-coeffs[0], coeffs[1])
        return [x] if not residue and lo <= x <= hi else []
    from sympy import Poly, Symbol
    x = Symbol("x")
    polynomial = Poly.from_list(list(reversed(coeffs)), gens=x, domain="ZZ")
    return sorted(int(root) for root in polynomial.ground_roots()
                  if root.is_Integer and lo <= root <= hi)


def table_progressions(table):
    """Convert a genuine nonnegative compressed count table to disjoint occupied APs.

    On an active ray the numerator after multiplication by k! is
    product(j - knot + s for s=1,...,k), so all coefficients are integral.
    Signed rays are added before taking any roots.
    """
    domain = table.grid
    if not domain.stride:
        return [Progression(domain.base, 1, 1)] if table.knots.get(0, 0) > 0 else []
    pos = sorted({0, domain.size} | {i for i in table.knots if 0 <= i < domain.size})
    active = [0] * (table.degree + 1)
    result = []
    for lo, end in zip(pos, pos[1:]):
        coeff = table.knots.get(lo, 0)
        if coeff:
            term = [coeff]
            for s in range(1, table.degree + 1):
                linear = [0] * (len(term) + 1)
                for i, c in enumerate(term):
                    linear[i] += (s - lo) * c
                    linear[i + 1] += c
                term = linear
            active = [a + c for a, c in zip(active, term)]
        if not any(active):
            continue
        start = lo
        for zero in integer_roots(active.copy(), lo, end - 1) + [end]:
            if start < zero:
                first = domain.base + domain.stride * start
                if result and result[-1].last + domain.stride == first:
                    old = result.pop()
                    result.append(Progression(old.first, old.stride, old.size + zero - start))
                else:
                    result.append(Progression(first, domain.stride, zero - start))
            start = zero + 1
    return result


@dataclass(frozen=True)
class JointResult:
    status: str
    occupied: int
    tuples: tuple = ()
    shared_residue: int | None = None
    reason: str = ""


def joint_tuples(aps, p, root, rotations, count, *, timeout_ms=10000, resource_limit=None):
    """Exact feasibility over disjoint AP intervals, with lexicographically distinct tuples.

    This implementation delegates the union of linear branches to QF_LIA.
    A timeout or solver resource limit gives unknown. Exhaustively choosing
    APs and lex-order branches gives a separate fixed-dimensional IP bound.
    """
    import z3
    if count < 2 or p < 2 or not rotations or timeout_ms <= 0:
        raise ValueError("invalid multiplicity, modulus, rotations or timeout")
    if any(a.size <= 0 or a.stride <= 0 for a in aps):
        raise ValueError("nonempty progressions with positive strides required")
    if any(a.last >= b.first for a, b in zip(aps, aps[1:])):
        raise ValueError("progression intervals must be ordered and disjoint")
    t = len(rotations)
    occupied = sum(ap.size for ap in aps)
    if occupied ** t < count:
        return JointResult("unsat", occupied, reason="fewer tuples than requested")
    solver = z3.SolverFor("QF_LIA")
    solver.set(timeout=timeout_ms)
    if resource_limit is not None:
        solver.set(rlimit=resource_limit)
    residue = z3.Int("joint_residue")
    solver.add(residue >= 0, residue < p)
    coefficients = [centered(pow(root, s, p), p) for s in rotations]
    rows = []
    for i in range(count):
        row = []
        for s in range(t):
            x, j = z3.Ints(f"raw_{i}_{s} pos_{i}_{s}")
            solver.add(z3.Or(*[z3.And(j >= 0, j < a.size, x == a.first + a.stride * j)
                               for a in aps]))
            row.append(x)
        solver.add(sum(c * x for c, x in zip(coefficients, row)) == residue + p * z3.Int(f"wrap_{i}"))
        if rows:
            prior = rows[-1]
            solver.add(z3.Or(*[z3.And(*(prior[k] == row[k] for k in range(j)), prior[j] < row[j])
                               for j in range(t)]))
        rows.append(row)
    answer = solver.check()
    if answer == z3.unknown:
        return JointResult("unknown", occupied, reason=solver.reason_unknown())
    if answer == z3.unsat:
        assert occupied ** t <= (count - 1) * p
        return JointResult("unsat", occupied)
    model = solver.model()
    raw = tuple(tuple(model.eval(x).as_long() for x in row) for row in rows)
    common = model.eval(residue).as_long()
    assert len(set(raw)) == count and tuple(sorted(raw)) == raw
    assert all(any(ap.contains(x) for ap in aps) for row in raw for x in row)
    assert all(sum(c * x for c, x in zip(coefficients, row)) % p == common for row in raw)
    return JointResult("sat", occupied, raw, common)


class BoxStop(Exception):
    """A resource limit with no mathematical infeasibility implication."""


def boxed_lists(box, coeffs, p, target, limit, stats, *, scan_cap, call_cap, timeout_ms):
    """Enumerate at most limit modular solutions in one ordinary integer box.

    On a large box, branch on a mixed-radix interval using feasibility queries
    in just t+1 integer variables. No order is assumed of a solver model.
    """
    import z3
    sizes = [hi - lo + 1 for lo, hi in box]
    factors = [1]
    for length in sizes:
        factors.append(factors[-1] * length)
    volume = factors[-1]
    if volume <= scan_cap:
        stats["small_box_points"] += volume
        result = []
        for point in product(*(range(lo, hi + 1) for lo, hi in box)):
            if sum(c * x for c, x in zip(coeffs, point)) % p == target:
                result.append(point)
                if len(result) == limit:
                    break
        return result
    solver = z3.SolverFor("QF_LIA")
    solver.set(timeout=timeout_ms)
    axes = [z3.Int(f"box_axis_{i}") for i in range(len(box))]
    for axis, (lo, hi) in zip(axes, box):
        solver.add(axis >= lo, axis <= hi)
    solver.add(sum(c * axis for c, axis in zip(coeffs, axes)) == target + p * z3.Int("wrap"))
    key = sum(f * (axis - lo) for f, axis, (lo, _) in zip(factors, axes, box))
    todo = [(0, volume - 1)]
    result = []
    while todo:
        lower, upper = todo.pop()
        stats["ip_calls"] += 1
        if call_cap is not None and stats["ip_calls"] > call_cap:
            raise BoxStop("IP query limit")
        solver.push()
        solver.add(key >= lower, key <= upper)
        answer = solver.check()
        if answer == z3.unknown:
            raise BoxStop(f"box solver: {solver.reason_unknown()}")
        if answer == z3.sat:
            if lower == upper:
                model = solver.model()
                result.append(tuple(model.eval(axis).as_long() for axis in axes))
                if len(result) == limit:
                    break
            else:
                mid = (lower + upper) // 2
                todo.extend(((mid + 1, upper), (lower, mid)))
        solver.pop()
    return result


def box_join(aps, p, root, rotations, count, *, scan_cap=64, call_cap=None,
             box_cap=None, arrangement_cap=None, timeout_ms=10000):
    """Exact arbitrary-fragment join for occupied progressions on one common grid.

    Every overflow returns unknown. UNSAT includes all fragment boxes and
    all compatible translated-box overlaps at actual integer positions.
    """
    if p < 2 or count < 2 or not rotations or timeout_ms <= 0 or scan_cap < 0:
        raise ValueError("invalid search parameters")
    if any(a.size <= 0 or a.stride <= 0 for a in aps):
        raise ValueError("each progression must be positive")
    if any(a.last >= b.first for a, b in zip(aps, aps[1:])):
        raise ValueError("progression intervals must be ordered and disjoint")
    stats = dict(boxes=0, difference_boxes=0, differences=0, arrangement_cells=0,
                 small_box_points=0, ip_calls=0, center_ray_hits=0)
    occupied = sum(a.size for a in aps)
    t = len(rotations)
    if occupied ** t < count:
        return JointResult("unsat", occupied, reason="fewer tuples than requested"), stats
    actual_strides = {a.stride for a in aps if a.size > 1}
    if len(actual_strides) > 1:
        raise ValueError("the difference-box join requires one common grid stride")
    stride = next(iter(actual_strides), 1)
    base = aps[0].first
    if any((a.first - base) % stride for a in aps):
        raise ValueError("all occupied intervals must lie on one translated grid")
    segments = [((a.first - base) // stride, (a.last - base) // stride) for a in aps]
    if box_cap is not None and len(aps) ** t > box_cap:
        return JointResult("unknown", occupied, reason="product box limit"), stats
    boxes = list(product(segments, repeat=t))
    stats["boxes"] = len(boxes)
    weights = tuple(centered(pow(root, s, p), p) for s in rotations)
    coeffs = tuple(centered(stride * w, p) for w in weights)

    def finish(rows, phase):
        actual = tuple(sorted(tuple(base + stride * x for x in row) for row in rows))
        assert len(set(actual)) == count
        assert all(any(a.contains(x) for a in aps) for row in actual for x in row)
        residues = {sum(w * x for w, x in zip(weights, row)) % p for row in actual}
        assert len(residues) == 1
        return JointResult("sat", occupied, actual, residues.pop(), phase), stats

    def query(box, target, limit):
        return boxed_lists(box, coeffs, p, target, limit, stats, scan_cap=scan_cap,
                           call_cap=call_cap, timeout_ms=timeout_ms)

    try:
        for box in boxes:
            center = tuple((low + hi) // 2 for low, hi in box)
            # One exact coordinate-period orbit can expose the whole fiber quota immediately.
            for i, ((low, hi), c) in enumerate(zip(box, coeffs)):
                step = p // gcd(p, c)
                first = low + (center[i] - low) % step
                if (hi - first) // step + 1 >= count:
                    rows = [center[:i] + (first + j * step,) + center[i + 1:] for j in range(count)]
                    stats["center_ray_hits"] += 1
                    return finish(rows, "canonical center")
            residue = sum(c * x for c, x in zip(coeffs, center)) % p
            rows = query(box, residue, count)
            if len(rows) >= count:
                return finish(rows, "canonical center")

        max_differences = 4 ** t * (count - 1)
        for x_box in boxes:
            rectangles = []
            for y_box in boxes:
                # Coordinatewise longer intervals make an ACTUAL product box.
                # Cut Y-X into at most four center-translatable parts per axis.
                diff_box = tuple((yl - xh, yh - xl)
                                 for (xl, xh), (yl, yh) in zip(x_box, y_box))
                stats["difference_boxes"] += 1
                deltas = query(diff_box, 0, max_differences + 1)
                assert len(deltas) <= max_differences
                stats["differences"] += len(deltas)
                for delta in deltas:
                    rect = tuple((max(xl, yl - d), min(xh, yh - d))
                                 for (xl, xh), (yl, yh), d in zip(x_box, y_box, delta))
                    assert all(lo <= hi for lo, hi in rect)
                    rectangles.append((rect, delta))
            if len(rectangles) < count:
                continue
            cuts = []
            for i, (lo, hi) in enumerate(x_box):
                endpoints = {lo, hi + 1}
                for rect, _ in rectangles:
                    a, b = rect[i]
                    endpoints.update((a, b + 1))
                cuts.append(sorted(endpoints)[:-1])
            for anchor in product(*cuts):
                stats["arrangement_cells"] += 1
                if arrangement_cap is not None and stats["arrangement_cells"] > arrangement_cap:
                    raise BoxStop("arrangement cell limit")
                matches = []
                for rect, delta in rectangles:
                    if all(lo <= u <= hi for u, (lo, hi) in zip(anchor, rect)):
                        matches.append(tuple(u + d for u, d in zip(anchor, delta)))
                        if len(matches) == count:
                            return finish(matches, "difference boxes")
    except BoxStop as stop:
        return JointResult("unknown", occupied, reason=str(stop)), stats
    assert occupied ** t <= (count - 1) * p
    return JointResult("unsat", occupied, reason="difference boxes exhausted"), stats


def recovered_joint_word(result, lift_at, rotations, n, p, omega, conductor_index,
                         coset, source_energy, B, *, weights=None):
    """Return the shortest actual pair in a SAT model, verified in the original lattice."""
    if result.status != "sat":
        raise ValueError("a SAT model is required")
    if len(set(rotations)) != len(rotations) or any(not 0 <= s < conductor_index for s in rotations):
        raise ValueError("rotations must occupy disjoint block cosets")
    if weights is None:
        weights = [centered(pow(omega, j, p), p) for j in range(n)]
    if len(weights) != n or any(w % p != pow(omega, j, p) for j, w in enumerate(weights)):
        raise ValueError("raw weights must lift the original evaluation row")
    cached, composite_words = {}, []
    for row in result.tuples:
        pieces = []
        for s, raw in zip(rotations, row):
            if raw not in cached:
                word = lift_at(raw)
                assert len(word) == n and energy(word) == source_energy
                assert all(not value or i % conductor_index == coset for i, value in enumerate(word))
                assert sum(v * w for v, w in zip(word, weights)) == raw
                cached[raw] = word
            pieces.append(rotate(cached[raw], s))
        vector = tuple(sum(column) for column in zip(*pieces))
        assert energy(vector) == len(rotations) * source_energy
        assert sum(v * pow(omega, j, p) for j, v in enumerate(vector)) % p == result.shared_residue
        composite_words.append(vector)
    assert len(set(composite_words)) == len(composite_words)
    best = min((difference(a, b) for a, b in combinations(composite_words, 2)), key=energy)
    assert 0 < energy(best)
    assert sum(v * pow(omega, j, p) for j, v in enumerate(best)) % p == 0
    N = len(composite_words)
    upper_numerator = 2 * N * len(rotations) * source_energy
    assert (N - 1) * energy(best) <= upper_numerator
    if upper_numerator < (N - 1) * (B + 1):
        assert energy(best) <= B
    return best if energy(best) <= B else None


def audit_joint():
    from native_exterior_tree import Grid, Table, Tree, table_count

    for p, omega, e, B, N, wanted in [(17, 3, 1, 5, 4, "sat"), (97, 8, 1, 4, 2, "unsat")]:
        n = 8
        weights = [centered(pow(omega, i, p), p) for i in range(n)]
        tree = Tree(weights, B, 0, degree=1, cap=256)
        node = tree.root.left
        table = node.tables[e]
        aps = table_progressions(table)
        explicit = set(make_block(n, p, omega, 2, 0, e, B, 0).lifts)
        assert {a.first + a.stride * j for a in aps for j in range(a.size)} == explicit
        result = joint_tuples(aps, p, omega, (0, 1), N)
        assert result.status == wanted
        boxed, work = box_join(aps, p, omega, (0, 1), N)
        assert boxed.status == wanted
        if wanted == "sat":
            assert boxed.reason == "difference boxes"
            assert recovered_joint_word(boxed, lambda raw: tree._word_at(node, e, raw, 0),
                                        (0, 1), n, p, omega, 2, 0, e, B) is not None
        # Limiting either frontend does not transfer its timeout into a NO.
        assert box_join(aps, p, omega, (0, 1), N, box_cap=1)[0].status == "unknown"
        print("exact difference-box price", p, boxed.status, boxed.reason, work)
        if wanted == "unsat":
            assert result.occupied ** 2 == 64 <= (N - 1) * p
            assert len({(a + omega * b) % p for a, b in product(explicit, repeat=2)}) == 64
        else:
            witness = recovered_joint_word(result, lambda raw: tree._word_at(node, e, raw, 0),
                                          (0, 1), n, p, omega, 2, 0, e, B)
            assert witness is not None and 2 * N * 2 * e < (N - 1) * (B + 1)
            print("joint tuple model", result.tuples, "verified energy", energy(witness))
        print("joint feasibility", p, "occupied", len(explicit), "APs", len(aps), "N", N, result.status)

    # Independent multiplicity comparison for varying common strides, fragment
    # widths, and tuple dimension, including strides divisible by the modulus.
    from collections import Counter
    from random import Random
    rng = Random(20261204)
    for _ in range(48):
        p = rng.choice((5, 7, 11, 17))
        h, base = rng.choice((1, 2, 3, p)), rng.randrange(-7, 8)
        rotations = tuple(range(rng.choice((1, 2, 3))))
        omega = rng.randrange(1, p)
        segments, raw = [], []
        j = 0
        for _ in range(rng.randrange(1, 4)):
            length = rng.randrange(1, 4)
            a = Progression(base + h * j, h, length)
            segments.append(a)
            raw.extend(a.first + h * i for i in range(length))
            j += length + rng.randrange(1, 3)
        multiplicity = Counter(sum(pow(omega, i, p) * x for i, x in zip(rotations, xs)) % p
                               for xs in product(raw, repeat=len(rotations)))
        N = rng.randrange(2, min(8, len(raw) ** len(rotations) + 2))
        boxed, _ = box_join(segments, p, omega, rotations, N)
        assert boxed.status == ("sat" if max(multiplicity.values()) >= N else "unsat")
    print("48 independent box multiplicity comparisons passed")

    # One degree-two true nonnegative piece with an interior integer zero.
    # Coefficients here are differences of the zero extension of (i-mid)^2.
    mid, high = 2 ** 127, 2 ** 128
    def sequence(i):
        return (i - mid) ** 2 if 0 <= i <= high else 0
    knots = {i: sequence(i) - 3 * sequence(i-1) + 3 * sequence(i-2) - sequence(i-3)
             for i in (0, 1, 2, high + 1, high + 2, high + 3)}
    table = Table(Grid(7, 3, high + 1), 2, knots)
    aps = table_progressions(table)
    assert len(aps) == 2 and sum(a.size for a in aps) == high
    assert table_count(table, 7 + 3 * mid) == 0 and not any(a.contains(7 + 3 * mid) for a in aps)
    model = joint_tuples(aps, 257, 3, (0, 1), 3)
    assert model.status == "sat"
    boxed, work = box_join(aps, 257, 3, (0, 1), 3)
    assert boxed.status == "sat" and work["center_ray_hits"] == 1
    # Exercise actual large-box IP with no small-point scan, plus its independent cap.
    short = [Progression(0, 1, 5)]
    boxed, work = box_join(short, 23, 5, (0, 1), 2, scan_cap=0)
    expected = joint_tuples(short, 23, 5, (0, 1), 2)
    assert boxed.status == expected.status == "sat" and work["ip_calls"] > 0
    assert box_join(short, 23, 5, (0, 1), 2, scan_cap=0, call_cap=0)[0].status == "unknown"
    limited = joint_tuples(aps, 257, 3, (0, 1), 3, resource_limit=1)
    assert limited.status == "unknown"
    print("wide joint test", model.occupied, "occupied labels in two APs; limited run", limited.status)

def audit():
    # Every supplied block word has a distinct ordinary residue. The direct
    # small-instance certificate of minimality is independent of the move search.
    for n, p, omega, stride_cap, step_cap, only_long in [
            (16, 641, 4, 8, 4, False), (128, 257, 3, 1, 3, True)]:
        block = make_block(n, p, omega, 2, 0, 1, 4, 0)
        assert len(block.lifts) == len({raw % p for raw in block.lifts}) == n
        assert set(block.multiplicities.values()) == {1}
        hit = search(block, (0, 1), stride_cap, step_cap, long_only=only_long)
        assert hit is not None and energy(hit.word) == 4
        if n == 16:
            assert hit.method == "separable two-sample price"
            weights = [pow(omega, i, p) for i in range(n)]
            first = [sum(1 for x in brute_words(n, e, True)
                         if sum(w * v for w, v in zip(weights, x)) % p == 0)
                     for e in range(1, 5)]
            assert first[:3] == [0, 0, 0] and first[3] > 0
            print("independent shell counts", first)
            assert search(block, (0, 1), stride_cap, 1) is None
        else:
            assert hit.method == "long-run guarantee" and hit.run_length == 6
        nonzero = [(i, v) for i, v in enumerate(hit.word) if v]
        starts = tuple(hit.progression_start + hit.progression_stride * j for j in hit.starts)
        print(n, p, hit.method, "distinct block residues", n, "AP stride", hit.progression_stride,
              "raw starts", starts, "step", hit.step, "run", hit.run_length, "pair", hit.pair,
              "shared residue", hit.shared_residue, "word", nonzero)

    # Signed wrap and empty/capped-domain controls.
    assert rotate((1, 2, 3, 4), 2) == (-3, -4, 1, 2)
    no_cell = make_block(16, 641, 4, 2, 0, 1, 4, 10 ** 7)
    assert search(no_cell, (0, 1), 8, 4) is None



def audit_conditional_means():
    from fractions import Fraction
    from collections import defaultdict

    n, p, omega, e, B = 8, 17, 3, 2, 4
    weights = [centered(pow(omega, i, p), p) for i in range(n)]
    exterior = exterior_hull(weights[1::2], B-e)
    lifts = defaultdict(list)
    for block in brute_words(n//2, e, True):
        raw = sum(a*b for a,b in zip(weights[::2], block))
        if exterior.contains(-raw):
            lifts[raw].append(tuple(v for x in block for v in (x,0)))
    means = {raw: tuple(Fraction(sum(column), len(words)) for column in zip(*words))
             for raw, words in lifts.items()}

    def cost(x, y):
        return 2*e - 2*sum(a*b for a,b in zip(means[x], means[y]))

    # A modular step with a nonsingleton physical fiber.
    first, second = (12,6), (10,12)
    assert len(lifts[6]) == 2 and (first[1]-first[0]+omega*(second[1]-second[0])) % p == 0
    assert cost(*first) + cost(*second) == B < 4*e
    for u,v,y,z in product(*(lifts[x] for x in first+second)):
        word = tuple(a-b+c-d for a,b,c,d in zip(v,u,rotate(z,1),rotate(y,1)))
        assert energy(word) == B and sum(a*b for a,b in zip(word,weights)) % p == 0

    # Also acquire the starts within a bounded step search.
    selected = []
    for a in range(-6,7):
        for b in range(-6,7):
            if not a or not b or (a+omega*b) % p:
                continue
            arms = [min(((cost(y,y+d), y) for y in lifts if y+d in lifts), default=None)
                    for d in (a,b)]
            if all(arms) and sum(arm[0] for arm in arms) < B+1:
                selected.append((a,b,arms))
    assert selected
    print("high-grade first moments: acquired", len(selected), "steps; checked both lifts at raw score 6")


if __name__ == "__main__":
    audit()
    audit_joint()
    audit_conditional_means()
