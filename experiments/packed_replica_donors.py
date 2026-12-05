"""Count real half-tape completions and draw a wide-carry terminal witness."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd
from random import Random

from flint import fmpz
from scalar_replica_windows import (
    Half,
    Replica,
    assemble,
    check,
    independent_audit,
    q,
    ternary_halves,
)


def subsets(mask, degree):
    bits = []
    while mask:
        bit = mask & -mask
        bits.append(bit)
        mask -= bit
    for size in range(min(degree, len(bits)) + 1):
        yield from map(sum, combinations(bits, size))


def support_index(records, active_mask, degree, alias, order, work):
    values = {}
    for raw, record in records:
        idx = raw % alias if alias else raw
        powers = (1, raw, raw * raw)[: order + 1]
        for mask in subsets(record.mask & active_mask, degree):
            row = values.setdefault(mask, {})
            entry = row.setdefault(idx, [0] * (order + 1))
            for j, add in enumerate(powers):
                entry[j] += add
            work["subset moment entries"] += len(powers)
    return values


def pack_row(row, degree, width, work):
    length = max(row) + 1
    order = degree + 1
    work["packed input bytes"] += length * width * order
    arrays = [bytearray(length * width) for _ in range(order)]
    for i, entry in row.items():
        for j, v in enumerate(entry):
            start = i * width
            arrays[j][start : start + width] = v.to_bytes(width, "little")
    return [fmpz(int.from_bytes(a, "little")) for a in arrays]


def coefficient(row, i, width):
    return int.from_bytes(row[i * width : (i + 1) * width], "little")


class ScoreTile:
    """The two literal physical tapes in one actual root cell."""

    def __init__(self, left, right):
        l0 = min(x for x, _ in left)
        r1 = max(y for y, _ in right)
        self.origin = l0 - r1
        step = 0
        for atoms, pivot in ((left, l0), (right, r1)):
            for key, _ in atoms:
                step = gcd(step, key - pivot)
        self.step = step or 1
        self.left = [((s - l0) // self.step, u) for s, u in left]
        self.right = [((r1 - t) // self.step, v) for t, v in right]
        self.height = max(x for x, _ in self.left) + max(y for y, _ in self.right)
        cover = []
        for side in (left, right):
            u = 0
            for _, word in side:
                u |= word.mask
            cover.append(u)
        self.common = cover[0] & cover[1]
        self.degree = min(
            max((u.mask & self.common).bit_count() for _, u in side)
            for side in (left, right)
        )

    def count_arrays(self, alias, work, byte_cap=None):
        order = 2 if alias else 0
        length = min(2 * alias - 1, self.height + 1) if alias else self.height + 1
        bound = (
            (1 << self.degree)
            * len(self.left)
            * len(self.right)
            * (self.height + 1) ** order
        )
        width = max(1, (bound.bit_length() + 7) // 8)
        if byte_cap is not None and length * width * (order + 1) > byte_cap:
            return None
        l = support_index(self.left, self.common, self.degree, alias, order, work)
        r = support_index(self.right, self.common, self.degree, alias, order, work)
        pos, neg = [fmpz(0)] * (order + 1), [fmpz(0)] * (order + 1)
        for mask in l.keys() & r.keys():
            a, b = (
                pack_row(l[mask], order, width, work),
                pack_row(r[mask], order, width, work),
            )
            products = [a[0] * b[0]]
            work["packed convolutions"] += 1
            if order:
                products.extend(
                    (
                        a[1] * b[0] + a[0] * b[1],
                        a[2] * b[0] + 2 * a[1] * b[1] + a[0] * b[2],
                    )
                )
                work["packed convolutions"] += 5
            out = neg if mask.bit_count() % 2 else pos
            for j, value in enumerate(products):
                out[j] += value
                work["signed accumulation byte bound"] += length * width
        rows = []
        for a, b in zip(pos, neg):
            assert a >= b
            rows.append(int(a - b).to_bytes(length * width, "little"))
        work["packed output bytes"] += length * width * len(rows)
        return rows, width

    def exact(self, work, byte_cap=1 << 20):
        result = self.count_arrays(0, work, byte_cap)
        if result is None:
            return None
        [row], width = result
        counts = {}
        for i in range(self.height + 1):
            work["count digits read"] += 1
            population = coefficient(row, i, width)
            if population:
                counts[self.origin + self.step * i] = population
        return counts

    def sparse(self, moduli, work, byte_cap=1 << 20):
        seen = {}
        for modulus in moduli:
            result = self.count_arrays(modulus, work, byte_cap)
            if result is None:
                work["aliased refusal"] += 1
                continue
            rows, width = result
            population = 0
            for i in range(modulus):
                work["aliased buckets tested"] += 1
                c, s, t = [
                    coefficient(row, i, width) + coefficient(row, i + modulus, width)
                    for row in rows
                ]
                population += c
                if c and c * t == s * s:
                    y, rem = divmod(s, c)
                    assert not rem
                    label = self.origin + self.step * y
                    assert seen.get(label, c) == c
                    seen[label] = c
            if sum(seen.values()) == population:
                return seen
        return None


def local_tiles(replica):
    halves = defaultdict(lambda: ([], []))
    for wing, row in enumerate((replica.left, replica.right)):
        for label, records in row.items():
            halves[label // replica.width][wing].extend((label, h) for h in records)
    return {j: ScoreTile(a, b) for j, (a, b) in halves.items() if a and b}


def physical_pool(replica, work):
    counts = Counter()
    tiles = local_tiles(replica)
    for tile in tiles.values():
        exact = tile.exact(work)
        if exact is None:
            return None
        counts.update(exact)
    return counts


def reverse_chain(terminal, ratio, copies, error, bound):
    values = [terminal]
    while len(values) < copies:
        parent = (values[-1] + ratio // 2) // ratio
        if abs(parent) > bound or abs(values[-1] - ratio * parent) > error:
            return None
        values.append(parent)
    return tuple(reversed(values))


def price_ancestor_keys(counts, predecessors, ratio, error, bound, work):
    copies = len(predecessors) + 1
    terminal = []
    exposures = [Counter() for _ in predecessors]
    for d, population in sorted(counts.items()):
        trajectory = reverse_chain(d, ratio, copies, error, bound)
        work["terminal support tests"] += 1
        if trajectory is None or trajectory[0] != 0:
            continue
        terminal.append((trajectory, population))
        for before, key in zip(exposures, trajectory[:-1]):
            before[key] += population

    occupied = []
    missed = []
    for source, loads in zip(predecessors, exposures):
        witnesses = {}
        lost = 0
        for key, volume in loads.most_common():
            work["distinct named predecessors"] += 1
            record = next(source.named(key, work), None)
            if record is None:
                lost += volume
            else:
                witnesses[key] = record
        occupied.append(witnesses)
        missed.append(lost)

    kept = [
        (route, c)
        for route, c in terminal
        if all(d in dict_ for d, dict_ in zip(route, occupied))
    ]
    assert sum(c for _, c in kept) >= sum(c for _, c in terminal) - sum(missed)
    return kept, occupied, (len(terminal), tuple(missed))


def physical_halves(weights, positions, grade, modulus, first, work):
    fixed = ((0, first),) if first else ()
    out = []
    for support in combinations(positions, grade - len(fixed)):
        for signs in product((-1, 1), repeat=len(support)):
            word = fixed + tuple(zip(support, signs))
            mask = sum(1 << i for i, _ in word)
            score = sum(weights[i] * v for i, v in word) % modulus
            out.append(Half(word, mask, score))
            work["physical half records"] += 1
    return out


def native_control():
    n, prime, root = 16, 1153, 194
    cap, ratio, error, copies = 50, 9, 2, 3
    weights = [pow(root, i, prime) for i in range(n)]
    audit = independent_audit(weights, prime)
    assert (ratio + 1) * cap * 2 < prime
    assert cap * (ratio - 1) + error * ratio ** (copies - 1) < ratio ** (copies - 1) * (
        ratio - 1
    )
    prep = Counter()
    light = (
        ternary_halves(weights, 2, prime, 1, prep),
        ternary_halves(weights, 2, prime, 0, prep),
    )
    right = physical_halves(weights, range(8, 16), 4, prime, 0, prep)
    left = [
        physical_halves(weights, range(1, 8), 4, prime, sign, prep) for sign in (-1, 1)
    ]
    replicas = [Replica(*light, prime, 1, cap + 1, prep)]
    replicas += [
        Replica(a, right, prime, ratio**j, cap + 1, prep) for j, a in enumerate(left, 1)
    ]
    work = Counter()
    terminal_pool = physical_pool(replicas[-1], work)
    assert terminal_pool is not None
    candidates, witnesses, (arithmetic_count, missed) = price_ancestor_keys(
        terminal_pool, replicas[:-1], ratio, error, cap, work
    )
    pack_audit = Counter()
    pools = [physical_pool(arm, pack_audit) for arm in replicas[:-1]] + [terminal_pool]
    direct = Counter()
    assert pools == [arm.histogram(direct) for arm in replicas]
    terminal_total = sum(terminal_pool.values())
    covered = sum(population for _, population in candidates)
    assert all(
        all(hist.get(value, 0) for hist, value in zip(pools, route))
        for route, _ in candidates
    )
    assert covered > 0
    # One rank in the certified normalized terminal source.
    rank = Random(7223).randrange(covered)
    for selected, population in candidates:
        if rank < population:
            break
        rank -= population
    else:
        raise AssertionError("one certified terminal rank")
    work["final terminal rank draws"] += 1
    terminal = next(
        pair
        for j, pair in enumerate(replicas[-1].named(selected[-1], work))
        if j == rank
    )
    donors = [row[value] for row, value in zip(witnesses, selected[:-1])]
    words = [assemble(record, n) for record in (*donors, terminal)]
    assert q(words[0]) == 4 and check(words[0], weights, prime) == 0
    assert all(
        (ratio**j * check(word, weights, prime) - d) % prime == 0
        for j, (word, d) in enumerate(zip(words, selected))
    )
    print(
        "Native first shell",
        dict(audit),
        "independent local populations",
        [sum(h.values()) for h in pools],
    )
    print(
        "Wide carry",
        (cap, ratio, error, copies),
        "terminal mass",
        terminal_total,
        "arithmetic terminal keys",
        arithmetic_count,
        "covered mass",
        covered,
        "retained keys",
        len(candidates),
        "upstream missing masses",
        missed,
        "one sampled trajectory",
        selected,
    )
    print(
        "Charged packed/readout",
        dict(prep),
        dict(work),
        "extra predecessor pack audit",
        dict(pack_audit),
        "independent tile audit",
        dict(direct),
    )


def sparse_control():
    n = 300
    step = 1 << 113
    first = [(i * step, Half(((i + 1, 1),), 1 << (i + 1), 0)) for i in range(n)]
    second = [
        (i * step, Half(((0, 1), (n + i + 1, 1)), 1 | (1 << (n + i + 1)), 0))
        for i in range(n)
    ]
    first.append((1, Half(((0, 1),), 1, 0)))
    tile = ScoreTile(first, second)
    assert tile.step == 1 and tile.height.bit_length() > 120
    work = Counter()
    assert tile.exact(work) is None
    assert tile.sparse((11,), work) is None
    work.clear()
    scores = tile.sparse((11, 607), work)
    expected = {j * step: n - abs(j) for j in range(1 - n, n)}
    assert scores == expected
    print(
        "Wide sparse physical spectrum",
        tile.height.bit_length(),
        len(scores),
        sum(scores.values()),
        dict(work),
    )


if __name__ == "__main__":
    native_control()
    sparse_control()
