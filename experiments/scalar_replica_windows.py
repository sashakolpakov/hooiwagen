"""Price independent root windows at named scaled discrepancies."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations, product
from math import gcd
from random import Random


@dataclass(frozen=True)
class Half:
    word: tuple
    mask: int
    residue: int


@dataclass(frozen=True)
class ScoreCell:
    lower: int
    upper: int
    origin: int = 0
    stride: int = 1

    def owns(self, value):
        if not self.lower <= value <= self.upper:
            return False
        return (
            value == self.origin
            if not self.stride
            else (value - self.origin) % self.stride == 0
        )


@dataclass(frozen=True)
class ScoreBand:
    first: int
    last: int
    step: int
    coordinates: tuple

    def targets(self):
        return range(self.first, self.last + 1, self.step)


AMBIGUOUS_WRAP = object()


def ceil_div(value, divisor):
    return -(-value // divisor)


def merge_congruence(x, g, y, h):
    shared = gcd(g, h)
    if (y - x) % shared:
        return None
    right = h // shared
    correction = (
        ((y - x) // shared * pow(g // shared, -1, right)) % right if right > 1 else 0
    )
    return (x + correction * g) % (g * right), g * right


def linear_congruence(coefficient, value, modulus):
    common = gcd(coefficient, modulus)
    if value % common:
        return None
    period = modulus // common
    return (
        (value // common * pow(coefficient // common, -1, period) % period, period)
        if period > 1
        else (0, 1)
    )


def common_band(cells, ratios, prime):
    """Solve the entire affine/stride shadow when every carry is determined."""
    assert len(cells) == len(ratios) + 1 and all(k > 0 for k in ratios)
    affine = [(1, 0)]
    for before, after, ratio in zip(cells, cells[1:], ratios):
        min_wrap = ceil_div(ratio * before.lower - after.upper, prime)
        max_wrap = (ratio * before.upper - after.lower) // prime
        if min_wrap > max_wrap:
            return None
        stride = gcd(ratio * before.stride, after.stride)
        signed = ratio * before.origin - after.origin
        if stride:
            congruence = linear_congruence(prime, signed, stride)
            if congruence is None:
                return None
            origin, period = congruence
            first = origin + ceil_div(min_wrap - origin, period) * period
            if first > max_wrap:
                return None
            if first + period <= max_wrap:
                return AMBIGUOUS_WRAP
            min_wrap = first
        else:
            if signed % prime or not min_wrap <= signed // prime <= max_wrap:
                return None
            min_wrap = signed // prime
        m, b = affine[-1]
        affine.append((ratio * m, ratio * b - min_wrap * prime))

    origin, stride = 0, 1
    lo, hi = cells[0].lower, cells[0].upper
    for (a, b), cell in zip(affine, cells):
        lo = max(lo, ceil_div(cell.lower - b, a))
        hi = min(hi, (cell.upper - b) // a)
        offset = cell.origin - b
        if not cell.stride:
            if offset % a:
                return None
            fixed = offset // a
            lo, hi = max(lo, fixed), min(hi, fixed)
            continue
        congruence = linear_congruence(a, offset, cell.stride)
        if congruence is None:
            return None
        y, h = congruence
        merged = merge_congruence(origin, stride, y, h)
        if merged is None:
            return None
        origin, stride = merged
    first = origin + ceil_div(lo - origin, stride) * stride
    return ScoreBand(first, hi, stride, tuple(affine)) if first <= hi else None


def ternary_halves(weights, grade, prime, force, work):
    n = len(weights)
    # force = +/-1 pins the left digit zero site. force = 0 excludes it.
    fixed = [(0, force)] if force else []
    rest = grade - bool(fixed)
    out = []
    for support in combinations(range(1, n), rest):
        for signs in product((-1, 1), repeat=rest):
            word = tuple(fixed + list(zip(support, signs)))
            mask = sum(1 << i for i, _ in word)
            outcome = sum(weights[i] * s for i, s in word) % prime
            out.append(Half(word, mask, outcome))
            work["physical half records"] += 1
    return out


class Replica:
    def __init__(self, left, right, prime, multiplier, width, work):
        self.left, self.right = defaultdict(list), defaultdict(list)
        self.prime, self.multiplier, self.width = prime, multiplier, width
        for row, tape, sign in ((self.left, left, 1), (self.right, right, -1)):
            for half in tape:
                row[sign * multiplier * half.residue % prime].append(half)
                work["placed half records"] += 1

    def named(self, value, work):
        """Return physical pairs passing both tests in some common tile."""
        for s, left in self.left.items():
            t = s - value
            work["named endpoint lookups"] += 1
            if t // self.width != s // self.width:
                continue
            for a in left:
                for b in self.right.get(t, ()):
                    work["named compatible pair tests"] += 1
                    if a.mask & b.mask:
                        continue
                    yield a, b

    def histogram(self, work):
        """Independent finite control, materializing every passing discrepancy."""
        counts = Counter()
        tiles = defaultdict(list)
        for s, tape in self.right.items():
            tiles[s // self.width].extend((s, b) for b in tape)
        for s, tape in self.left.items():
            for a in tape:
                for t, b in tiles[s // self.width]:
                    work["full tile pair tests"] += 1
                    if a.mask & b.mask == 0:
                        counts[s - t] += 1
        return counts


def assemble(pair, n):
    a, b = pair
    word = [0] * n
    for i, s in (*a.word, *b.word):
        assert word[i] == 0
        word[i] = s
    return tuple(word)


def q(word):
    return sum(s * s for s in word)


def parity_moments(replica, score, n, grade, work):
    moments = {}
    for a, b in replica.named(score, work):
        mask = a.mask | b.mask
        count, energy, summed = moments.get(mask, (0, 0, None))
        if summed is None:
            summed = [0] * n
        for i, value in (*a.word, *b.word):
            summed[i] += value
            work["independent physical moment updates"] += 1
        moments[mask] = count + 1, energy + grade, summed
    return moments


def cross_parity_variation(left, right, work):
    """Price the actual parity-gated physical discrepancy by separate marks."""
    value = paths = 0
    for key in left.keys() & right.keys():
        m, q_m, u = left[key]
        n, q_n, v = right[key]
        paths += m * n
        value += m * q_n + n * q_m - 2 * sum(a * b for a, b in zip(u, v))
        work["cross moment coordinate products"] += len(u)
    return paths, value


def check(word, weights, prime):
    return sum(a * s for a, s in zip(weights, word)) % prime


def make_replicas(weights, prime, grade, width, scales, prep):
    first = ternary_halves(weights, grade // 2, prime, 1, prep)
    second = ternary_halves(weights, grade // 2, prime, -1, prep)
    right = ternary_halves(weights, grade - grade // 2, prime, 0, prep)
    return [
        Replica(first if j % 2 == 0 else second, right, prime, a, width, prep)
        for j, a in enumerate(scales)
    ]


def independent_audit(weights, prime):
    n = len(weights)
    output = Counter()
    for grade in range(1, 5):
        for support in combinations(range(n), grade):
            for signs in product((-1, 1), repeat=grade):
                if sum(weights[j] * s for j, s in zip(support, signs)) % prime == 0:
                    output[grade] += 1
    # The only other integral words through four are the single +/-2 digits.
    assert all(2 * a % prime for a in weights)
    assert output == {4: 32}
    return output


def centered_limit(M, ratio, copies):
    return M // ratio ** (copies - 1)


def run():
    n, prime, root = 16, 1153, 194
    weights = [pow(root, j, prime) for j in range(n)]
    audit = independent_audit(weights, prime)
    M = 96
    scale = (prime - 1) // M - 1
    assert (scale + 1) * M < prime and centered_limit(M, scale, 3) == 0
    multipliers = [1, scale, scale * scale]
    full = common_band([ScoreCell(-M, M)] * 3, [scale] * 2, prime)
    partial = common_band([ScoreCell(-M, M)] * 2, [scale], prime)
    assert isinstance(full, ScoreBand) and list(full.targets()) == [0]
    assert isinstance(partial, ScoreBand) and list(partial.targets()) == list(
        range(-8, 9)
    )

    prep = Counter()
    arms = make_replicas(weights, prime, 4, M + 1, multipliers, prep)
    named_work = Counter()
    zero_sets = [
        {assemble(pair, n) for pair in lane.named(0, named_work)} for lane in arms
    ]
    assert all(zero_sets) and not set.intersection(*zero_sets)
    assert all(
        q(f) == 4 and check(f, weights, prime) == 0 for lane in zero_sets for f in lane
    )
    control_work = Counter()
    distributions = [lane.histogram(control_work) for lane in arms]
    final = {
        d
        for d in range(-M, M + 1)
        if all(row.get(d * scale**j, 0) for j, row in enumerate(distributions))
    }
    assert final == {0}
    print(
        "Original first shell",
        dict(audit),
        "replica projections",
        [len(row) for row in distributions],
    )
    print(
        "Distinct native parents per replica",
        [len(lane) for lane in zero_sets],
        "common parents",
        0,
    )
    print(
        "Three independent zero targets",
        dict(prep),
        dict(named_work),
        "full histogram",
        dict(control_work),
    )

    prep = Counter()
    trial = 6
    arms = make_replicas(weights, prime, trial, M + 1, multipliers[:2], prep)
    low = centered_limit(M, scale, 2)
    work = Counter()
    report = None
    for d in range(-low, low + 1):
        if d == 0:
            continue
        work["partial foreign targets"] += 1
        left = {}
        for a, b in arms[0].named(d, work):
            left.setdefault(a.mask | b.mask, (a, b))
        for a, b in arms[1].named(scale * d, work):
            parity = a.mask | b.mask
            if parity not in left:
                continue
            x, y = assemble(left[parity], n), assemble((a, b), n)
            assert x[0] == 1 and y[0] == -1
            assert check(x, weights, prime) == check(y, weights, prime) == d % prime
            assert all((a - b) % 2 == 0 for a, b in zip(x, y))
            z = tuple((a - b) // 2 for a, b in zip(x, y))
            assert (
                q(x) == q(y) == trial
                and 0 < q(z) < trial
                and check(z, weights, prime) == 0
            )
            report = d, tuple((i, a) for i, a in enumerate(z) if a), q(z)
            break
        if report:
            break
    assert report and report[2] == 4
    print(
        "Two partial replicas at cap",
        trial,
        "range",
        (-low, low),
        "sparse native lift",
        report,
    )
    print("Charged partial search", dict(prep), dict(work))
    assert report[0] == -low
    marks = Counter()
    left = parity_moments(arms[0], -low, n, trial, marks)
    right = parity_moments(arms[1], -scale * low, n, trial, marks)
    matching, variation = cross_parity_variation(left, right, marks)
    assert matching > 0 and variation >= 4 * matching
    quote = sum(m for m, _, _ in left.values()) * sum(m for m, _, _ in right.values())
    print(
        "Independent parity-moment certificate",
        len(left),
        len(right),
        matching,
        variation,
        "raw cross pair quote",
        quote,
        "charged",
        dict(marks),
    )


def carry_controls():
    rng = Random(723)
    prime = 101
    states = Counter()
    for _ in range(1600):
        count = rng.randrange(2, 5)
        cells = []
        for _ in range(count):
            lower = rng.randrange(-80, 81)
            cells.append(
                ScoreCell(
                    lower,
                    lower + rng.randrange(32),
                    rng.randrange(-50, 51),
                    rng.randrange(7),
                )
            )
        ratios = [rng.randrange(2, 8) for _ in range(count - 1)]
        actual = set()
        for x in range(cells[0].lower, cells[0].upper + 1):
            if not cells[0].owns(x):
                continue
            value = x
            for c, k in zip(cells[1:], ratios):
                residue = k * value % prime
                value = c.lower + (residue - c.lower) % prime
                if not c.owns(value):
                    break
            else:
                actual.add(x)
        answer = common_band(cells, ratios, prime)
        if answer is AMBIGUOUS_WRAP:
            states["charged fallback"] += 1
        elif answer is None:
            assert not actual
            states["exact empty"] += 1
        else:
            assert set(answer.targets()) == actual
            states["exact target band"] += 1
    print("Random affine carry controls", dict(states))

    prime = (1 << 127) - 1
    x = prime // 5 + 271
    actual = x, 11 * x % prime, 22 * x % prime
    radii = prime // 10, prime // 10, 1 << 16
    strides = 1 << 23, 1 << 23, 1
    cells = [ScoreCell(z - r, z + r, z, g) for z, r, g in zip(actual, radii, strides)]
    lo = ceil_div(11 * cells[0].lower - cells[1].upper, prime)
    hi = (11 * cells[0].upper - cells[1].lower) // prime
    assert hi > lo
    band = common_band(cells, [11, 2], prime)
    assert isinstance(band, ScoreBand) and list(band.targets()) == [x]
    assert all(a * x + b == v for (a, b), v in zip(band.coordinates, actual))
    print(
        "127-bit stride wrap control",
        (lo, hi),
        "narrowed to one exact target with bit length",
        x.bit_length(),
    )


if __name__ == "__main__":
    run()
    carry_controls()
