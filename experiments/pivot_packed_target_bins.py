"""Use exact packed moments to answer narrowed integer target bins."""

import argparse
import random
from bisect import bisect_left
from itertools import combinations
from math import gcd, prod

import pivot_quarter_target_tree as base
from flint import fmpz

SIGNS = (1, 1, -1)
PAIRS = tuple((i, j, 3 - i - j) for i, j in combinations(range(3), 2))
REVERSE_BYTES = bytes(int(f"{i:08b}"[::-1], 2) for i in range(256))
FIXTURES = {
    "67073": (64, 67073, 1266),
    "47809": (16, 47809, 21588),
    "4166689": (16, 4166689, 3129791),
    "6394600193": (128, 6394600193, 2277866849),
    "5233184513": (128, 5233184513, 3567123032),
}


def charge(work, label, amount, budget):
    work[label] += amount
    work["paid search work"] += amount
    if work["paid search work"] > budget:
        raise base.Budget


def limits(sizes, hulls, i, j):
    stride = gcd(hulls[i][2], hulls[j][2]) or 1
    origin = sum(hulls[k][int(SIGNS[k] < 0)] * SIGNS[k] for k in (i, j))
    widths = tuple((hulls[k][1] - hulls[k][0]) // stride for k in (i, j))
    height = sum(widths)
    width = max(1, (min(sizes[i], sizes[j]).bit_length() + 7) // 8)
    return origin, stride, widths, height, width


def integer_histogram(keys, length, origin, stride, sign, modulus, order):
    values = tuple([0] * length for _ in range(order + 1))
    for key in keys:
        raw = (key * sign - origin) // stride
        index = raw % modulus if modulus else raw
        values[0][index] += 1
        if order:
            values[1][index] += raw
            values[2][index] += raw * raw
    return values


def pack(row, width):
    return fmpz(
        int.from_bytes(b"".join(x.to_bytes(width, "little") for x in row), "little")
    )


def coefficient(row, index, width):
    start = index * width
    return int.from_bytes(row[start : start + width], "little")


def pass_count(tapes, views, modulus, work, budget):
    sizes = [base.count(v) for v in views]
    width = ((sizes[0] * sizes[1]).bit_length() + 7) // 8
    charge(work, "certificate convolution bytes", width * (4 * modulus - 1), budget)
    charge(work, "certificate physical entries", sum(sizes), budget)
    factors = []
    for tape, view in zip(tapes[:2], views[:2]):
        histogram = [0] * modulus
        for key in tape.keys[slice(*view)]:
            histogram[key % modulus] += 1
        factors.append(pack(histogram, width))
    packed = int(factors[0] * factors[1]).to_bytes((2 * modulus - 1) * width, "little")
    total = 0
    for key in tapes[2].keys[slice(*views[2])]:
        r = key % modulus
        total += coefficient(packed, r, width) + coefficient(packed, r + modulus, width)
    return total


def certificate_descent(tapes, moduli, work, budget):
    """Acquire a raw equality whenever the measured pass credit is positive."""
    if any(not row.keys for row in tapes):
        return 0, None
    moduli = tuple(moduli)
    product = 1
    for q in moduli:
        if q < 2 or gcd(product, q) != 1:
            raise ValueError("Certificate moduli must be pairwise coprime.")
        product *= q
    views = tuple((0, len(row.keys)) for row in tapes)
    hulls = [row.hull(v) for row, v in zip(tapes, views)]
    height = max(abs(hulls[0][a] + hulls[1][a] - hulls[2][1 - a]) for a in (0, 1))
    if not height:
        return prod(map(base.count, views)), [row.keys[0] for row in tapes]
    bound = height.bit_length() - 1
    weights = [q.bit_length() - 1 for q in moduli]
    gain = sum(weights) - bound
    if gain <= 0:
        return 0, None

    def credit(box):
        return sum(
            w * pass_count(tapes, box, q, work, budget) for w, q in zip(weights, moduli)
        ) - bound * prod(map(base.count, box))

    amount = credit(views)
    if amount <= 0:
        return 0, None
    lower = (amount + gain - 1) // gain
    while (size := max(map(base.count, views))) > 1:
        j = max(range(3), key=lambda k: base.count(views[k]))
        lo, hi = views[j]
        mid = lo + size // 2
        left = views[:j] + ((lo, mid),) + views[j + 1 :]
        keep = credit(left)
        if keep > 0:
            views, amount = left, keep
        else:
            views = views[:j] + ((mid, hi),) + views[j + 1 :]
            amount -= keep
    answer = [row.keys[a] for row, (a, _) in zip(tapes, views)]
    assert answer[0] + answer[1] == answer[2] and amount > 0
    return lower, answer


def signed_hull(hull, sign):
    return hull[:2] if sign > 0 else (-hull[1], -hull[0])


def corridor_check(tapes, views, hulls, orientation, work, budget, force=False):
    """Inspect only the pair records that reach the third row's score hull."""
    a, b, k = orientation
    low, high = signed_hull(hulls[k], -SIGNS[k])
    use_bounds = force or 3 * (high - low) < 2 * (hulls[b][1] - hulls[b][0])
    for u in tapes[a].keys[slice(*views[a])]:
        row = views[b]
        if use_bounds:
            base.need(work, "corridor queries", budget)
            l, h = low - SIGNS[a] * u, high - SIGNS[a] * u
            row = (
                tapes[b].clip(row, l, h) if SIGNS[b] > 0 else tapes[b].clip(row, -h, -l)
            )
        for v in tapes[b].keys[slice(*row)]:
            base.need(work, "terminal pair tests", budget)
            w = -(SIGNS[a] * u + SIGNS[b] * v) * SIGNS[k]
            if tapes[k].owns(w, views[k]):
                answer = [None] * 3
                answer[a], answer[b], answer[k] = u, v, w
                return answer
    return None


class ResidueIndex:
    """Range occupancy and occurrence positions in a fixed small modulus."""

    def __init__(self, tape, modulus, work, budget):
        self.tape, self.modulus = tape, modulus
        count = len(tape.keys)
        charge(work, "sieve index slots", 2 * count, budget)
        self.positions = {}
        self.tree = [0] * (2 * count)
        for j, key in enumerate(tape.keys):
            r = key % modulus
            self.positions.setdefault(r, []).append(j)
            self.tree[j + count] = 1 << r
        for j in range(count - 1, 0, -1):
            self.tree[j] = self.tree[2 * j] | self.tree[2 * j + 1]

    def mask(self, view):
        left, right = (x + len(self.tape.keys) for x in view)
        result = 0
        while left < right:
            if left & 1:
                result |= self.tree[left]
                left += 1
            if right & 1:
                right -= 1
                result |= self.tree[right]
            left //= 2
            right //= 2
        return result

    def matches(self, residue, view):
        ids = self.positions[residue]
        lo = bisect_left(ids, view[0])
        hi = bisect_left(ids, view[1], lo)
        return (self.tape.keys[ids[i]] for i in range(lo, hi))


def rotate(mask, by, modulus):
    by %= modulus
    return ((mask << by) | (mask >> (modulus - by))) & ((1 << modulus) - 1)


def reverse(mask, modulus):
    reversed_bits = int.from_bytes(
        mask.to_bytes(modulus // 8, "little").translate(REVERSE_BYTES), "big"
    )
    return rotate(reversed_bits, 1, modulus)


def residue_check(tapes, views, hulls, orientation, work, budget, modulus):
    a, b, task = orientation
    indexes = []
    for j in (b, task):
        tape = tapes[j]
        if not hasattr(tape, "residue_indexes"):
            tape.residue_indexes = {}
        if modulus not in tape.residue_indexes:
            tape.residue_indexes[modulus] = ResidueIndex(tape, modulus, work, budget)
        indexes.append(tape.residue_indexes[modulus])
    middle, target = indexes
    charge(work, "sieve range masks", 2, budget)
    left_mask = middle.mask(views[b])
    right_mask = target.mask(views[task])
    if SIGNS[b] == SIGNS[task]:
        right_mask = reverse(right_mask, modulus)
    factor = -SIGNS[a] * SIGNS[b]
    l, h = signed_hull(hulls[task], -SIGNS[task])
    for u in tapes[a].keys[slice(*views[a])]:
        base.need(work, "sieve rotated mask tests", budget)
        common = left_mask & rotate(right_mask, factor * u, modulus)
        if not common:
            continue
        low, high = l - SIGNS[a] * u, h - SIGNS[a] * u
        second = (
            tapes[b].clip(views[b], low, high)
            if SIGNS[b] > 0
            else tapes[b].clip(views[b], -high, -low)
        )
        while common:
            bit = common & -common
            base.need(work, "sieve matched residue lookups", budget)
            for v in middle.matches(bit.bit_length() - 1, second):
                base.need(work, "terminal pair tests", budget)
                w = -SIGNS[task] * (SIGNS[a] * u + SIGNS[b] * v)
                if tapes[task].owns(w, views[task]):
                    output = [None] * 3
                    output[a], output[b], output[task] = u, v, w
                    return output
            common -= bit
    return None


def local_residue_check(tapes, views, hulls, orientation, work, budget, modulus):
    a, b, task = orientation
    left_mask = right_mask = 0
    buckets = {}
    for v in tapes[b].keys[slice(*views[b])]:
        base.need(work, "local sieve index entries", budget)
        r = SIGNS[b] * v % modulus
        left_mask |= 1 << r
        buckets.setdefault(r, []).append(v)
    for w in tapes[task].keys[slice(*views[task])]:
        base.need(work, "local sieve index entries", budget)
        right_mask |= 1 << (-SIGNS[task] * w % modulus)
    for u in tapes[a].keys[slice(*views[a])]:
        base.need(work, "sieve rotated mask tests", budget)
        common = left_mask & rotate(right_mask, -SIGNS[a] * u, modulus)
        while common:
            bit = common & -common
            base.need(work, "sieve matched residue lookups", budget)
            for v in buckets[bit.bit_length() - 1]:
                base.need(work, "terminal pair tests", budget)
                w = -SIGNS[task] * (SIGNS[a] * u + SIGNS[b] * v)
                if tapes[task].owns(w, views[task]):
                    output = [None] * 3
                    output[a], output[b], output[task] = u, v, w
                    return output
            common -= bit
    return None


def admissible(count, total, square, upper):
    """Sharp integer interval bounds on a list with specified count and sum."""
    if not count or not upper:
        return not total and not square
    if total < 0 or total > count * upper or (total - square) % 2:
        return False
    average, up = divmod(total, count)
    minimum = (count - up) * average * average + up * (average + 1) ** 2
    full, rem = divmod(total, upper)
    maximum = full * upper * upper + rem * rem
    return minimum <= square <= maximum


def classify(residue, target, modulus, height, counts, sums, squares):
    """Return -1 for excluded, 1 for present and 0 for unresolved."""
    if not counts:
        return -1
    if counts * squares == sums * sums:
        return 1 if sums == counts * target else -1
    upper = (height - residue) // modulus
    total = (sums - counts * residue) // modulus
    square = (squares - 2 * residue * sums + counts * residue * residue) // (
        modulus * modulus
    )
    t = (target - residue) // modulus
    if square - 2 * t * total + counts * t * t < counts:
        return 1
    can_have = admissible(counts - 1, total - t, square - t * t, upper)
    if not can_have:
        return -1
    # At most three quotient values. Lagrange interpolation gives the exact count.
    if upper <= 2:
        multiplicity = (
            counts - (3 * total - square) // 2,
            2 * total - square,
            (square - total) // 2,
        )[t]
        return 1 if multiplicity else -1
    return 0


class PackedBin:
    def __init__(self, tapes, views, orientation, work, budget, modulus=0):
        self.tapes, self.views, self.orientation = tapes, views, orientation
        self.work, self.budget, self.modulus = work, budget, modulus
        i, j, self.k = orientation
        sizes = [base.count(v) for v in views]
        hulls = [row.hull(v) for row, v in zip(tapes, views)]
        self.origin, self.stride, widths, self.height, width = limits(
            sizes, hulls, i, j
        )
        order = 2 if modulus else 0
        lengths = tuple(min(w + 1, modulus) if modulus else w + 1 for w in widths)
        self.width = width
        if modulus:
            # Residue buckets can contain many pairs for a single coefficient.
            self.width = (
                (sizes[i] * sizes[j] * (1 + self.height) ** 2).bit_length() + 7
            ) // 8
        output_size = sum(lengths) - 1
        charge(
            work,
            "packed coefficient bytes",
            (order + 1) * (sum(lengths) + output_size) * self.width,
            budget,
        )
        charge(work, "packed physical entries", sizes[i] + sizes[j], budget)
        packed = []
        for row, length in zip((i, j), lengths):
            sign = SIGNS[row]
            origin = hulls[row][int(sign < 0)] * sign
            vals = integer_histogram(
                tapes[row].keys[slice(*views[row])],
                length,
                origin,
                self.stride,
                sign,
                modulus,
                order,
            )
            packed.append(tuple(pack(v, self.width) for v in vals))
        left, right = packed
        products = [left[0] * right[0]]
        if order:
            products.extend(
                (
                    left[1] * right[0] + left[0] * right[1],
                    left[2] * right[0] + 2 * left[1] * right[1] + left[0] * right[2],
                )
            )
        self.rows = tuple(
            int(value).to_bytes(output_size * self.width, "little")
            for value in products
        )

    def read(self, key):
        score, rem = divmod(-SIGNS[self.k] * key - self.origin, self.stride)
        if rem or not 0 <= score <= self.height:
            return -1
        if not self.modulus:
            return 1 if coefficient(self.rows[0], score, self.width) else -1
        residue = score % self.modulus
        entries = []
        for row in self.rows:
            entries.append(
                coefficient(row, residue, self.width)
                + coefficient(row, residue + self.modulus, self.width)
            )
        return classify(residue, score, self.modulus, self.height, *entries)

    def scan_targets(self):
        remaining = []
        for key in self.tapes[self.k].keys[slice(*self.views[self.k])]:
            charge(self.work, "packed target reads", 1, self.budget)
            answer = self.read(key)
            if answer > 0:
                return self.witness(key), remaining
            if not answer:
                remaining.append(key)
        return None, remaining

    def witness(self, key):
        i, j, k = self.orientation
        if base.count(self.views[j]) < base.count(self.views[i]):
            i, j = j, i
        for a in self.tapes[i].keys[slice(*self.views[i])]:
            charge(self.work, "packed witness lift tests", 1, self.budget)
            b = -(SIGNS[k] * key + SIGNS[i] * a) * SIGNS[j]
            if self.tapes[j].owns(b, self.views[j]):
                answer = [None] * 3
                answer[i], answer[j], answer[k] = a, b, key
                return answer
        raise AssertionError("a certified packed target must lift")


def packed_three_way(
    tapes, budget, work, threshold, plain=False, view=None, sieve=False
):
    if plain or any(not row.keys for row in tapes):
        return original_three_way(tapes, budget, work, threshold, plain, view)
    initial = tuple((0, len(row.keys)) for row in tapes)
    if view is not None:
        initial = (view, *initial[1:])

    def visit(views):
        sizes = [base.count(v) for v in views]
        hulls = [row.hull(v) for row, v in zip(tapes, views)]
        quote = base.pair_quote(views)
        exact = []
        for i, j, k in PAIRS:
            _, _, widths, height, width = limits(sizes, hulls, i, j)
            cost = (sum(widths) + height + 3) * width + sum(sizes)
            if cost < min(1 << 25, quote):
                exact.append((cost, (i, j, k)))
        if exact:
            _, orientation = min(exact)
            pbin = PackedBin(tapes, views, orientation, work, budget)
            found, remaining = pbin.scan_targets()
            assert not remaining or found
            return found

        if quote <= threshold:
            a, b, k = min(PAIRS, key=lambda ijk: sizes[ijk[0]] * sizes[ijk[1]])
            if sizes[a] > sizes[b]:
                a, b = b, a
            if sieve == "range" and sizes[b] >= 15 and sizes[k] <= 1365:
                return residue_check(tapes, views, hulls, (a, b, k), work, budget, 4096)
            if sieve == "local" and 3 * sum(sizes) < 2 * quote and sizes[k] <= 96:
                return local_residue_check(
                    tapes, views, hulls, (a, b, k), work, budget, 256
                )
            return corridor_check(tapes, views, hulls, (a, b, k), work, budget)

        def split_offers():
            for j, (a, b) in enumerate(views):
                if b - a < 2:
                    continue
                middle = (a + b) // 2
                chosen = []
                for idx in ((a, middle), (middle, b)):
                    if child := base.narrow(
                        tapes, views[:j] + (idx,) + views[j + 1 :], work, budget
                    ):
                        chosen.append(child)
                yield sum(map(base.pair_quote, chosen)), j, chosen

        _, _, branches = min(split_offers(), key=lambda row: row[:2])
        for child in sorted(branches, key=base.pair_quote):
            if answer := visit(child):
                return answer
        return None

    root = base.narrow(tapes, initial, work, budget)
    return None if root is None else visit(root)


original_three_way = base.three_way


def controls():
    rng = random.Random(13871)
    for _ in range(600):
        rows = tuple(
            base.Tape(dict.fromkeys(rng.sample(range(-40, 41), rng.randrange(1, 25))))
            for _ in range(3)
        )
        views = tuple((0, len(row.keys)) for row in rows)
        for orient in PAIRS:
            i, j, k = orient
            present = {
                -(SIGNS[i] * a + SIGNS[j] * b) * SIGNS[k]
                for a in rows[i].keys
                for b in rows[j].keys
            }
            for q in (0, 2, 5, 11, 37):
                obj = PackedBin(rows, views, orient, base.Counter(), 1 << 32, q)
                for z in rows[k].keys:
                    v = obj.read(z)
                    assert v == 0 or (v == 1) == (z in present)
                    assert q or v
                    if v == 1:
                        a, b, c = obj.witness(z)
                        assert a + b == c
            middle = []
            for lo, hi in views:
                start = rng.randrange(lo, hi)
                middle.append((start, rng.randrange(start + 1, hi + 1)))
            hulls = [row.hull(v) for row, v in zip(rows, middle)]
            actual = bool(
                {
                    a + b
                    for a in rows[0].keys[slice(*middle[0])]
                    for b in rows[1].keys[slice(*middle[1])]
                }
                & set(rows[2].keys[slice(*middle[2])])
            )
            for method in (residue_check, local_residue_check):
                witness = method(
                    rows, middle, hulls, orient, base.Counter(), 1 << 32, 128
                )
                assert bool(witness) == actual
                if witness:
                    assert witness[0] + witness[1] == witness[2]
    print("Verified all three orientations on 600 exhaustive random controls.")
    step = 1 << 112
    n = 10_000
    rows = (
        base.Tape(dict.fromkeys(step * i for i in range(n))),
        base.Tape(dict.fromkeys(step * i for i in range(n))),
        base.Tape(dict.fromkeys(step * i for i in range(n, 2 * n))),
    )
    views = tuple((0, len(row.keys)) for row in rows)
    work = base.Counter()
    result, _ = PackedBin(rows, views, PAIRS[0], work, 1 << 30).scan_targets()
    assert result and result[0] + result[1] == result[2]
    print("112-bit stride control", f"pair quote={n * n}", dict(work))
    # Alternating wide aliases distinguish the exact interval test from bucket occupancy.
    q = 101
    rows = (
        base.Tape(dict.fromkeys(q * i for i in [0, 1, 1000, 1001])),
        base.Tape(dict.fromkeys(q * i + 1 for i in [0, 1, 1000, 1001])),
        base.Tape(dict.fromkeys(q * i + 1 for i in [0, 999, 1000, 1500, 2002])),
    )
    views = tuple((0, len(row.keys)) for row in rows)
    work = base.Counter()
    obj = PackedBin(rows, views, PAIRS[0], work, 1 << 30, q)
    print("Alias control", [obj.read(z) for z in rows[-1].keys], dict(work))
    h = 3 * 5 * 7 * 11
    rows = tuple(base.Tape(dict.fromkeys(keys)) for keys in ((0, h), (0, h), (h,)))
    moduli = (3, 5, 7, 11, 103)
    work = base.Counter()
    lower, witness = certificate_descent(rows, moduli, work, 1 << 30)
    assert lower == 1 and witness[0] + witness[1] == witness[2]
    print("Positive modular certificate", lower, "with witness", witness, dict(work))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture", choices=FIXTURES)
    parser.add_argument("--cap", type=int)
    parser.add_argument("--through", action="store_true")
    parser.add_argument("--plain", action="store_true")
    parser.add_argument("--sieve", choices=("local", "range"))
    parser.add_argument("--budget", type=int, default=7_000_000)
    parser.add_argument("--threshold", type=int, default=96)
    args = parser.parse_args()
    if args.fixture is None:
        controls()
    else:

        def solve(tapes, budget, work, threshold, plain=False, view=None):
            return packed_three_way(
                tapes, budget, work, threshold, plain, view, args.sieve
            )

        base.three_way = solve
        base.replay(
            *FIXTURES[args.fixture],
            args.cap,
            args.through,
            args.budget,
            args.threshold,
            args.plain,
            None,
            False,
        )
