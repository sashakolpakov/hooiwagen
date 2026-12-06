"""Certify shortest rotation orbits by complementary key intervals on a pinned support.

The solver receives a degree, a split prime and a root. It acquires its catalogues
grade by grade. A separate antipodal-pivot join audits every grade afterwards.
"""

import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import cache
from heapq import heappop, heappush
from itertools import combinations
from math import isqrt

from flint import fmpz


@cache
def digit_patterns(sites, energy):
    """All signed nonzero digit tuples of this length and exact energy."""
    if sites == 0:
        return ((),) if energy == 0 else ()
    if energy < sites:
        return ()
    patterns = []
    for magnitude in range(1, isqrt(energy - sites + 1) + 1):
        for tail in digit_patterns(sites - 1, energy - magnitude * magnitude):
            for digit in (magnitude, -magnitude):
                patterns.append((digit, *tail))
    return tuple(patterns)


class Catalogue:
    """Keys sort first, with an injective encoding of each physical arm below the key."""

    def __init__(self, powers, prime, sites, energy, site_bits):
        digit_bits = max(1, (2 * isqrt(energy)).bit_length())
        self.size = sites
        self.digit_bits = digit_bits
        self.width = digit_bits + site_bits
        self.bits = sites * self.width
        self.limb_mask = (1 << self.width) - 1
        self.data = []
        patterns = digit_patterns(sites, energy)
        for positions in combinations(range(1, len(powers)), sites):
            for digits in patterns:
                key = payload = 0
                for index, digit in zip(positions, digits):
                    key += powers[index] * digit
                    code = 2 * (abs(digit) - 1) + (digit < 0)
                    payload = (payload << self.width) | (index << digit_bits) | code
                self.data.append(((key % prime) << self.bits) | payload)
        self.data.sort()

    def key(self, index):
        return self.data[index] >> self.bits

    def cut(self, key, start, stop):
        return bisect_left(self.data, key << self.bits, start, stop)

    def first_site(self, index, empty):
        if not self.size:
            return empty
        return (self.data[index] >> (self.width * (self.size - 1)) & self.limb_mask) >> self.digit_bits

    def last_site(self, index):
        return (self.data[index] & self.limb_mask) >> self.digit_bits if self.size else 0

    def word(self, index):
        value = self.data[index]
        output = []
        for _ in range(self.size):
            limb = value & self.limb_mask
            position, code = divmod(limb, 1 << self.digit_bits)
            magnitude = 1 + code // 2
            output.append((position, -magnitude if code % 2 else magnitude))
            value >>= self.width
        return tuple(reversed(output))

    def locate(self, key, word, start, stop):
        payload = 0
        for site, digit in word:
            code = 2 * (abs(digit) - 1) + (digit < 0)
            payload = (payload << self.width) | (site << self.digit_bits) | code
        entry = (key << self.bits) | payload
        i = bisect_left(self.data, entry, start, stop)
        return i if i < stop and self.data[i] == entry else None


class Bank:
    def __init__(self, powers, prime):
        self.powers = powers
        self.prime = prime
        self.site_bits = (len(powers) - 1).bit_length()
        self.tables = {}

    def get(self, size, energy):
        if (size, energy) not in self.tables:
            self.tables[size, energy] = Catalogue(self.powers, self.prime, size, energy, self.site_bits)
        return self.tables[size, energy]

    @property
    def records(self):
        return sum(len(tape.data) for tape in self.tables.values())


def rotate(word, distance, n):
    entries = []
    for site, digit in word:
        turns, index = divmod(site + distance, n)
        entries.append((index, -digit if turns % 2 else digit))
    return tuple(sorted(entries))


def canonical(word, n):
    """Return the least positive-at-zero rotation and the index taking it back to word."""
    options = []
    for site, digit in word:
        distance = -site if digit > 0 else n - site
        options.append((rotate(word, distance, n), -distance % (2 * n)))
    return min(options)


@dataclass(frozen=True)
class Chart:
    digit: int
    left: Catalogue
    right: Catalogue
    shift: int

    @property
    def support(self):
        return 1 + self.left.size + self.right.size


class Matches:
    """Rank the correctly ordered pairs in one equal-key block by suffix counts."""

    def __init__(self, chart, a, b, c, d, n):
        self.chart = chart
        self.a, self.b, self.c, self.d = a, b, c, d
        self.key = chart.left.key(a)
        self.sites = sorted((chart.right.first_site(j, n), j) for j in range(c, d))
        self.prefix = [0]
        for i in range(a, b):
            start = bisect_left(self.sites, (chart.left.last_site(i) + 1, -1))
            self.prefix.append(self.prefix[-1] + len(self.sites) - start)

    def unrank(self, index):
        row = bisect_right(self.prefix, index) - 1
        right_pos = len(self.sites) + index - self.prefix[row + 1]
        left = self.chart.left.word(self.a + row)
        right = self.chart.right.word(self.sites[right_pos][1])
        return ((0, self.chart.digit), *left, *((t, -v) for t, v in right))

    def rank(self, left, right, n):
        i = self.chart.left.locate(self.key, left, self.a, self.b)
        j = self.chart.right.locate(self.key - self.chart.shift, right, self.c, self.d)
        if i is None or j is None:
            return None
        row = i - self.a
        pos = bisect_left(self.sites, (self.chart.right.first_site(j, n), j))
        start = len(self.sites) - (self.prefix[row + 1] - self.prefix[row])
        return self.prefix[row] + pos - start if pos >= start else None


class PinnedState:
    def __init__(self, bank, energy):
        self.bank = bank
        self.energy = energy
        self.prefix = [0]
        self.blocks = []
        self.slots = {}

    def add(self, block, left_energy):
        slot = block.chart.support, block.chart.digit, left_energy, block.key
        assert slot not in self.slots
        self.slots[slot] = len(self.blocks)
        self.blocks.append(block)
        self.prefix.append(self.prefix[-1] + block.prefix[-1])

    def unrank_pin(self, index):
        if not 0 <= index < self.prefix[-1]:
            raise ValueError("pin rank outside certified set")
        j = bisect_right(self.prefix, index) - 1
        return self.blocks[j].unrank(index - self.prefix[j])

    def pin_rank(self, word):
        if not word or word[0][0] != 0 or word[0][1] <= 0:
            return None
        previous = -1
        total = 0
        for site, digit in word:
            if not previous < site < len(self.bank.powers) or digit == 0:
                return None
            total += digit * digit
            previous = site
        if total != self.energy:
            return None
        middle = 1 + (len(word) - 1) // 2
        left = word[1:middle]
        key = sum(self.bank.powers[i] * v for i, v in left) % self.bank.prime
        slot = len(word), word[0][1], sum(v * v for _, v in left), key
        j = self.slots.get(slot)
        if j is None:
            return None
        right = tuple((i, -v) for i, v in word[middle:])
        local = self.blocks[j].rank(left, right, len(self.bank.powers))
        return None if local is None else self.prefix[j] + local

    def preimage(self, word):
        """The unique accepted pin rank and rotation, or None for an uncovered word."""
        n = len(self.bank.powers)
        best = None
        for i, digit in word:
            distance = -i if digit > 0 else n - i
            rank = self.pin_rank(rotate(word, distance, n))
            if rank is not None and (best is None or rank < best[0]):
                best = rank, -distance % (2 * n)
        return best


class Grade:
    def __init__(self, bank, energy, order):
        self.bank = bank
        self.energy = energy
        self.n = len(bank.powers)
        self.order = order
        self.queue = []
        self.serial = 0
        self.pending = Counter()
        self.certified = Counter()
        self.state = PinnedState(bank, energy)
        self.stats = Counter()
        self.first = None
        for support in range(1, min(self.n, energy) + 1):
            small = (support - 1) // 2
            large = support - 1 - small
            for digit in range(1, isqrt(energy) + 1):
                rest = energy - digit * digit
                for e in range(small, rest - large + 1):
                    if digit_patterns(small, e) and digit_patterns(large, rest - e):
                        self.start(digit, bank.get(small, e), bank.get(large, rest - e))

    def start(self, digit, left, right):
        # Equality of keys means left == right - digit mod p. The physical
        # digits of the right word will be negated when the two arms are joined.
        p = self.bank.prime
        offset = digit % p
        nl, nr = len(left.data), len(right.data)
        li = left.cut(p - offset, 0, nl)
        ri = right.cut(offset, 0, nr)
        self.stats["chart splits"] += 1
        self.stats["bisections"] += 2
        self.push(Chart(digit, left, right, -offset), 0, li, ri, nr, 0)
        self.push(Chart(digit, left, right, p - offset), li, nl, 0, ri, 0)

    def push(self, chart, a, b, c, d, depth):
        if a == b or c == d:
            return
        left, right, shift = chart.left, chart.right, chart.shift
        if left.key(b - 1) < right.key(c) + shift or right.key(d - 1) + shift < left.key(a):
            return
        mass = (b - a) * (d - c)
        self.pending[chart.support] += mass
        self.serial += 1
        priority = -mass if self.order == "mass" else depth
        heappush(self.queue, (priority, self.serial, depth, chart, a, b, c, d))

    def equal_key(self, chart, a, b, c, d):
        if a == b or c == d:
            return
        block = Matches(chart, a, b, c, d, self.n)
        self.stats["equal-key records"] += b - a + d - c
        self.stats["site bisections"] += b - a
        count = block.prefix[-1]
        if count:
            left_energy = sum(v * v for _, v in chart.left.word(a))
            self.state.add(block, left_energy)
            self.certified[chart.support] += count
            if self.first is None:
                pin = block.unrank(0)
                assert sum(v * v for _, v in pin) == self.energy
                assert sum(self.bank.powers[i] * v for i, v in pin) % self.bank.prime == 0
                self.first = self.stats["probes"]

    def orbit_bounds(self, support):
        c = self.certified[support]
        return (c + support - 1) // support, (c + self.pending[support]) // support

    def run(self):
        while self.queue:
            _, _, depth, chart, a, b, c, d = heappop(self.queue)
            s = chart.support
            # Every orbit has exactly s rotations with a positive coefficient at site zero.
            lower, upper = self.orbit_bounds(s)
            if lower == upper:
                continue
            left, right, shift = chart.left, chart.right, chart.shift
            self.pending[s] -= (b - a) * (d - c)
            self.stats["probes"] += 1
            if b - a <= d - c:
                key = left.key((a + b) // 2)
            else:
                key = right.key((c + d) // 2) + shift
            lo = left.cut(key, a, b)
            hi = left.cut(key + 1, lo, b)
            ro = right.cut(key - shift, c, d)
            rh = right.cut(key - shift + 1, ro, d)
            self.stats["bisections"] += 4
            self.equal_key(chart, lo, hi, ro, rh)
            self.push(chart, a, lo, c, ro, depth + 1)
            self.push(chart, hi, b, rh, d, depth + 1)
        orbits = 0
        for s in self.pending:
            lower, upper = self.orbit_bounds(s)
            assert lower == upper
            orbits += lower
        return orbits


@dataclass
class Result:
    grade: int | None
    orbits: int
    state: PinnedState | None
    lower_probes: int
    first_probe: int | None
    full_probes: int | None
    work: Counter
    bounds: dict


def solve(bank, cap, order):
    history = Counter()
    for energy in range(1, cap + 1):
        grade = Grade(bank, energy, order)
        orbits = grade.run()
        previous = history["probes"]
        history.update(grade.stats)
        if orbits:
            bounds = {s: (c, c + grade.pending[s]) for s, c in grade.certified.items() if c}
            return Result(energy, orbits, grade.state, previous, grade.first, grade.stats["probes"],
                          history, bounds)
    return Result(None, 0, None, history["probes"], None, None, history, {})


def antipodal_audit(n, prime, powers, cap):
    """Independent fixed-pivot cover with direct complementary-key probes at all grades."""
    m = n // 2
    imag = powers[m]
    bank = Bank(powers[:m], prime)
    by_energy = {}
    for e in range(cap // 2 + 1):
        by_energy[e] = [bank.get(k, e) for k in range(min(e, m - 1) + 1) if digit_patterns(k, e)]
    found = defaultdict(set)
    lookups = 0
    for energy in range(1, cap + 1):
        for a in range(isqrt(energy) + 1):
            bound = isqrt(energy - a * a)
            for b in range(1 if a == 0 else -bound, bound + 1):
                rest = energy - a * a - b * b
                offset = (a + imag * b) % prime
                for e in range(min(rest, (energy - 1) // 2) + 1):
                    f = rest - e
                    if f > energy // 2:
                        continue
                    for left in by_energy[e]:
                        for right in by_energy[f]:
                            for i in range(len(left.data)):
                                target = imag * (left.key(i) + offset) % prime
                                j = right.cut(target, 0, len(right.data))
                                lookups += 1
                                while j < len(right.data) and right.key(j) == target:
                                    word = [(0, a)] if a else []
                                    word.extend(left.word(i))
                                    if b:
                                        word.append((m, b))
                                    word.extend((m + t, v) for t, v in right.word(j))
                                    assert sum(v * v for _, v in word) == energy
                                    assert sum(powers[t] * v for t, v in word) % prime == 0
                                    found[energy].add(canonical(word, n)[0])
                                    j += 1
    return found, lookups, bank.records


def replay(n, prime, omega, cap):
    if n < 4 or n & (n - 1) or cap < 1 or prime < 3 or not fmpz(prime).is_prime():
        raise ValueError("expected a dyadic degree >= 4, an odd prime and a positive cap")
    if pow(omega, n, prime) != prime - 1:
        raise ValueError("the supplied root must have order twice the degree")
    powers = tuple(pow(omega, j, prime) for j in range(n))
    bank = Bank(powers, prime)
    print(f"n={n} p={prime} omega={omega} cap={cap}", flush=True)
    runs = {order: solve(bank, cap, order) for order in ("breadth", "mass")}
    grade, orbits = runs["mass"].grade, runs["mass"].orbits
    assert (runs["breadth"].grade, runs["breadth"].orbits) == (grade, orbits)
    print(f"  shared physical catalogue records={bank.records}", flush=True)
    for order, result in runs.items():
        work = result.work
        print(f"  {order}: lower probes={result.lower_probes}, "
              f"first/full shell probes={result.first_probe}/{result.full_probes}, "
              f"threshold bisections={work['bisections']}, equal-key records={work['equal-key records']}, "
              f"site bisections={work['site bisections']}, pinned bounds by support={result.bounds}", flush=True)
    audit, lookups, audit_records = antipodal_audit(n, prime, powers, grade or cap)
    assert set(audit) == ({grade} if grade else set())
    reps = audit.get(grade, set())
    assert len(reps) == orbits
    print(f"  antipodal audit: physical records={audit_records}, single-key lookups={lookups}", flush=True)
    if grade is None:
        print(f"  certified empty at every positive energy through {cap}", flush=True)
        return
    for result in runs.values():
        state = result.state
        assert state is not None
        audited_reps = set()
        for j in range(state.prefix[-1]):
            pin = state.unrank_pin(j)
            assert state.pin_rank(pin) == j
            assert sum(v * v for _, v in pin) == grade
            assert sum(powers[t] * v for t, v in pin) % prime == 0
            audited_reps.add(canonical(pin, n)[0])
        assert audited_reps == reps
        for rep in reps:
            seed, offset = state.preimage(rep)
            for j in range(2 * n):
                word = rotate(rep, j, n)
                pair = state.preimage(word)
                assert pair == (seed, (offset + j) % (2 * n))
                assert rotate(state.unrank_pin(pair[0]), pair[1], n) == word
    print(f"  grade={grade} orbits={orbits} physical state size={2*n*orbits}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--instance", nargs=3, type=int, metavar=("N", "P", "ROOT"))
    parser.add_argument("--cap", type=int, help="maximum trial energy (default 5 for a supplied instance)")
    args = parser.parse_args()
    fixtures = [
        (64, 67073, 1266, 5),
        (128, 6394600193, 2277866849, 5),
        (128, 4294968833, 3579871529, 6),
        (256, 16777729, 14065548, 5),
        (512, 134224897, 29813029, 5),
        (256, 36379426288829756929, 27010622074569505089, 5),
        (512, 483090682994009821738038356936044815361, 42184139210362818379036683144966944679, 5),
    ]
    cases = [(*args.instance, 5)] if args.instance else fixtures
    for n, prime, root, limit in cases:
        replay(n, prime, root, limit if args.cap is None else args.cap)
