"""Acquire a proper cubic-image window from a relaxed original raw carry."""

from functools import cache
from itertools import combinations_with_replacement
from math import isqrt


def rotation(v, shift, n):
    shift %= n
    return ((v << shift) | (v >> (n - shift))) & ((1 << n) - 1)


def insert(basis, vector, witness=None):
    while vector:
        i = vector.bit_length() - 1
        if i not in basis:
            basis[i] = (vector, witness)
            return
        vector ^= basis[i][0]


def module(rows):
    out = {}
    for row in rows:
        insert(out, row)
    return out


def expand(basis):
    full = {0}
    for row, _ in basis.values():
        full |= {row ^ x for x in full}
    return full


def cubic_images(bits, n):
    digits = [(bits >> j) & 1 for j in range(n)]
    shifts = [rotation(bits, -j, n) for j in range(n)]
    for a in range(n):
        paired = [digits[j] * digits[(j+a) % n] for j in range(n)]
        for d in range(1, n):
            val = 0
            for i, present in enumerate(digits):
                if present and paired[i] != paired[(i+d) % n]:
                    val ^= shifts[i]
            yield val


def degree_four_span(weights, grade, pins, q, target):
    n = len(weights)
    monomial_masks = [i for i in range(1 << n) if i.bit_count() <= 4]

    @cache
    def evaluation(bits):
        return sum(1 << j for j, mask in enumerate(monomial_masks) if mask & ~bits == 0)

    states = {(0, 0): {0: (1, 0)}}
    counts = {(0, 0): 1}
    work = 0
    for i, weight in enumerate(weights):
        nxt = {}
        new_counts = {}
        for (norm, raw), basis in states.items():
            alphabet = [pins[i]] if i in pins else range(-isqrt(grade-norm), isqrt(grade-norm)+1)
            for a in alphabet:
                e = norm + a*a
                if e > grade:
                    continue
                tag = (e, (raw + a * weight) % q)
                new_counts[tag] = new_counts.get(tag, 0) + counts[norm, raw]
                out = nxt.setdefault(tag, {})
                for _, b in basis.values():
                    bits = b | ((a & 1) << i)
                    insert(out, evaluation(bits), bits)
                    work += 1
        states, counts = nxt, new_counts
    key = (grade, target % q)
    reps = [bits for _, bits in states.get(key, {}).values()]
    image = module(v for bits in reps for v in cubic_images(bits, n))
    return image, counts.get(key, 0), work


def grade_words(n, grade, pins, parity=None):
    def tail(position, energy_left):
        if position == n:
            if not energy_left:
                yield ()
            return
        a = isqrt(energy_left)
        digits = [pins[position]] if position in pins else range(-a, a+1)
        for digit in digits:
            if abs(digit) > a:
                continue
            if parity is not None and (digit & 1) != ((parity >> position) & 1):
                continue
            for suffix in tail(position + 1, energy_left-digit*digit):
                yield (digit, *suffix)
    yield from tail(0, grade)


def weights_at(n, prime, omega):
    return [(pow(omega, i, prime) + prime//2) % prime - prime//2 for i in range(n)]


class ModuleFour:
    """Exact Z/4 rows stored as two bit planes."""

    def __init__(self):
        self.units = {}
        self.even = {}

    def add(self, low, high):
        while low:
            i = low.bit_length() - 1
            bit = 1 << i
            if i not in self.units:
                if high & bit:
                    high ^= low
                self.units[i] = (low, high)
                insert(self.even, low)
                return
            u, v = self.units[i]
            coefficient_three = bool(high & bit)
            high ^= v ^ (u & ~low)
            if coefficient_three:
                high ^= u
            low ^= u
        insert(self.even, high)

    def generators(self):
        yield from self.units.values()
        yield from ((0, row) for row, _ in self.even.values())


def degree_four_mod4(weights, grade, pins, q, target):
    n = len(weights)
    terms = [marker for degree in range(5)
             for marker in combinations_with_replacement(range(n), degree)]
    locations = {term: i for i, term in enumerate(terms)}

    @cache
    def map_digit(i, a):
        return [(locations[tuple(j for j in term if j != i)], pow(a, term.count(i), 4))
                for term in terms]

    def apply(low, high, mapping):
        new_low, new_high = 0, 0
        for j, (i, factor) in enumerate(mapping):
            if not factor:
                continue
            val = ((low >> i) & 1) + 2 * ((high >> i) & 1)
            new_low |= ((val * factor) & 1) << j
            new_high |= (((val * factor) >> 1) & 1) << j
        return new_low, new_high

    start = ModuleFour()
    start.add(1, 0)
    states = {(0, 0): start}
    work = 0
    for i, weight in enumerate(weights):
        nxt = {}
        for (norm, raw), basis in states.items():
            alphabet = [pins[i]] if i in pins else range(-isqrt(grade-norm), isqrt(grade-norm)+1)
            for digit in alphabet:
                e = norm + digit*digit
                if e > grade:
                    continue
                tag = (e, (raw + digit*weight) % q)
                if tag not in nxt:
                    nxt[tag] = ModuleFour()
                mapping = map_digit(i, digit % 4)
                for lo, hi in basis.generators():
                    nxt[tag].add(*apply(lo, hi, mapping))
                    work += 1
        states = nxt
    return states[grade, target % q], locations, work


def negacyclic_marker(indices, n):
    parity = sum(i // n for i in indices) % 2
    return tuple(sorted(i % n for i in indices)), (-1 if parity else 1)


def cubic_mod4(module4, locations, n):
    def coefficients(a, d, r):
        out = {}
        for j in range(n):
            t, sign = negacyclic_marker((j, j, j+a, j+r), n)
            pos = locations[t]
            out[pos] = out.get(pos, 0) + sign
            t, sign = negacyclic_marker((j, j+d, j+d+a, j+r), n)
            pos = locations[t]
            out[pos] = out.get(pos, 0) - sign
        return [(i, c % 4) for i, c in out.items() if c % 4]

    for a in range(n):
        for d in range(1, n):
            polynomial = [coefficients(a, d, r) for r in range(n)]
            for low, high in module4.generators():
                yield [sum(c * (((low >> i) & 1) + 2 * ((high >> i) & 1))
                           for i, c in row) % 4 for row in polynomial]


def bits(word):
    return sum((a & 1) << i for i, a in enumerate(word))


def divide_pi(word):
    """Multiply by 2/(1+X) and divide the exact coefficient vector by two."""
    n = len(word)
    twice = []
    for j in range(n):
        total = 0
        for i in range(n):
            k = (j-i) % (2*n)
            total += (-1)**(i + k//n) * word[k % n]
        twice.append(total)
    assert all(a % 2 == 0 for a in twice)
    return [a // 2 for a in twice]


def positive_cut():
    n, p, omega, e = 8, 113, 35, 5
    q, target = 97, -113
    pins = {0: 1, 6: -1}
    row = weights_at(n, p, omega)
    basis, population, work = degree_four_span(row, e, pins, q, target)
    assert len(basis) == 5 and population == 2
    space = expand(basis)
    amplified = space & {rotation(v, 6, n) for v in space}
    assert len(amplified) == 8
    simple = [f for bits in space for f in grade_words(n, e, pins, bits)]
    cut = [f for bits in amplified for f in grade_words(n, e, pins, bits)]
    winners = [f for f in cut if sum(x*y for x, y in zip(f, row)) == target]
    assert len(simple) == 48 and len(cut) == 32 and len(winners) == 1

    source = list(grade_words(n, e, pins))
    root = [f for f in source if sum(x*y for x, y in zip(f, row)) == target]
    assert len(source) == 160 and root == winners
    relaxed = [f for f in source if (sum(x*y for x, y in zip(f, row)) - target) % q == 0]
    assert len(relaxed) == population and len(root) < population
    assert not any(sum(x*y for x, y in zip(f, row)) % p == 0
                   for k in range(1, e) for f in grade_words(n, k, {}))
    print(f"p{p} modular degree-four tape: {work:,} row propagations, relaxed population {population}")
    print(f"amplified cubic window rank {len(basis)}→3, physical counts 160→48→32, minimum verified")


def empty_window():
    n, p, omega, e = 8, 337, 191, 6
    q, target = 41, 0
    pins = {0: 1, 4: -1}
    row = weights_at(n, p, omega)
    basis, population, _work = degree_four_span(row, e, pins, q, target)
    assert not basis and population == 2
    assert not any(sum(x*y for x, y in zip(f, row)) == target for f in grade_words(n, e, pins))
    assert not any(sum(x*y for x, y in zip(f, row)) % p == 0
                   for k in range(1, e) for f in grade_words(n, k, {}))
    assert any(sum(x*y for x, y in zip(f, row)) % p == 0 for f in grade_words(n, e, {}))
    print(f"p{p} two relaxed grade-six records, zero cubic span excludes an original first-shell word")


def ramified_cut():
    n, p, omega, e = 8, 337, 191, 6
    q, target = 47, 0
    pins = {0: 1, 3: 1}
    row = weights_at(n, p, omega)
    binary, population, _ = degree_four_span(row, e, pins, q, target)
    actual4, locations, work = degree_four_mod4(row, e, pins, q, target)
    images = list(cubic_mod4(actual4, locations, n))
    assert expand(module(bits(t) for t in images)) == expand(binary) and population == 4
    assert any(sum(t[i] for i in range(1, n, 2)) % 2 for t in images)
    # All image parities have even sum, but an odd X^odd sum detects exact (1+X)-order 1.
    assert all(sum(t) % 2 == 0 for t in images)
    old = expand(binary)
    old &= {rotation(x, 3, n) for x in old}
    divided = expand(module(bits(divide_pi(t)) for t in images))
    divided &= {rotation(x, 3, n) for x in divided}
    words = list(grade_words(n, e, pins))
    old_words = [f for f in words if bits(f) in old]
    new_words = [f for f in words if bits(divide_pi(f)) in divided]
    assert len(words) == 252 and len(old_words) == 156 and len(new_words) == 52
    native = [f for f in words if sum(x*y for x, y in zip(f, row)) == target]
    assert len(native) == 1 and native[0] in new_words
    print(f"p{p} mod4 tape: {work:,} module-row propagations, common ramified order one")
    print("divided and shifted window changes the original count 156→52, preserving the native minimum")


if __name__ == "__main__":
    positive_cut()
    empty_window()
    ramified_cut()
