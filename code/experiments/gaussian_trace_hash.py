"""Exact Gaussian residue hashing on two original degree-four native metrics."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import isqrt


NATIVE_PRIME = 41
ROOT = 3
BASE = 13
IMAGE_I = 5
FIELD_SIZE = BASE**2


def field_product(a, b):
    return ((a[0] * b[0] + IMAGE_I * a[1] * b[1]) % BASE,
            (a[0] * b[1] + a[1] * b[0]) % BASE)


def trace_prefix(gauge, key, width):
    # Tr(w) and Tr(Xw) are independent. Here X^2=5 and X^13=-X.
    a, b = field_product(gauge, key)
    return (2 * a % BASE, 2 * IMAGE_I * b % BASE)[:width]


def field_key(word):
    return tuple((word[i] + IMAGE_I * word[i+2]) % BASE for i in range(2))


def native(word):
    return sum(x * ROOT**i for i, x in enumerate(word)) % NATIVE_PRIME == 0


def rotation(word):
    return (-word[-1], *word[:-1])


def energy(word, coupled):
    base = sum(x*x for x in word)
    if not coupled:
        return base
    return base + sum((x+y)**2 for x, y in zip(word, rotation(word)))


def encoded_bits(word, radius):
    width = (2*radius).bit_length()
    return tuple(((x + radius) >> j) & 1 for x in word for j in range(width))


def from_bits(bits, radius):
    width = (2*radius).bit_length()
    return tuple(sum(bits[i+j] << j for j in range(width)) - radius
                 for i in range(0, 4*width, width))


class DigitJoin:
    """Index one Gaussian slot by native syndrome and its trace contributions."""

    def __init__(self, grade, coupled, gauge, width, work):
        self.grade, self.coupled, self.work = grade, coupled, work
        q_bound = grade
        radius = isqrt(q_bound)
        digits = [(u, v) for u in range(-radius, radius+1)
                  for v in range(-radius, radius+1) if u*u + v*v <= q_bound]
        self.right = defaultdict(list)
        self.left = []
        work["indexed gauges"] += 1
        for side in range(2):
            for u, v in digits:
                residue = (ROOT**side * (u + ROOT**2*v)) % NATIVE_PRIME
                image = (u + IMAGE_I*v) % BASE
                key = (image, 0) if side == 0 else (0, image)
                readings = trace_prefix(gauge, key, width)
                if side == 0:
                    self.left.append((u, v, residue, readings))
                else:
                    self.right[residue, readings].append((u, v))
                work["Gaussian digit signatures"] += 1

    def words(self, bucket):
        self.work["bucket queries"] += 1
        for u, v, residue, readings in self.left:
            complement = tuple((target-current) % BASE
                               for target, current in zip(bucket, readings))
            self.work["native-and-trace lookups"] += 1
            for x, y in self.right.get((-residue % NATIVE_PRIME, complement), ()):
                self.work["original energy evaluations"] += 1
                word = (u, x, v, y)
                if energy(word, self.coupled) == self.grade:
                    yield word


def first_shell(coupled):
    incumbent = (-ROOT, 1, 0, 0)
    assert native(incumbent)
    cap = energy(incumbent, coupled)
    work = Counter()
    for grade in range(1, cap+1):
        join = DigitJoin(grade, coupled, (1, 0), 1, work)
        words = [word for b in range(BASE) for word in join.words((b,))]
        if words:
            assert len(set(words)) == len(words)
            return cap, grade, set(words), work
    raise AssertionError("the incumbent must occur")


def direct_audit(cap, grade, shell, coupled):
    radius = isqrt(cap)
    through = defaultdict(set)
    checked = 0
    for word in product(range(-radius, radius+1), repeat=4):
        checked += 1
        if native(word) and any(word):
            q = energy(word, coupled)
            if q <= grade:
                through[q].add(word)
    assert set(through) == {grade} and through[grade] == shell
    return checked


def prefix_replay(width, grade, shell, coupled):
    gauges = [g for g in product(range(BASE), repeat=2) if any(g)]
    buckets = list(product(range(BASE), repeat=width))
    keys = {word: field_key(word) for word in shell}
    assert len(set(keys.values())) == len(shell) and (0, 0) not in keys.values()
    radius = isqrt(grade)
    bit_rows = {word: encoded_bits(word, radius) for word in shell}
    bit_count = len(next(iter(bit_rows.values())))
    work = Counter()
    success = Counter()
    singleton = Counter()
    load_histogram = Counter()
    ordered_collisions = 0
    for gauge in gauges:
        join = DigitJoin(grade, coupled, gauge, width, work)
        reference = defaultdict(list)
        for word in shell:
            reference[trace_prefix(gauge, keys[word], width)].append(word)
        for bucket in buckets:
            # The pricer returns a count and all one-bit moments modulo two.
            count = 0
            sums = [0] * bit_count
            for word in join.words(bucket):
                count += 1
                for j, bit in enumerate(encoded_bits(word, radius)):
                    sums[j] += bit
            expected = reference[bucket]
            assert count == len(expected)
            assert sums == [sum(bit_rows[w][j] for w in expected)
                            for j in range(bit_count)]
            assert all(0 <= entry <= count for entry in sums)
            load_histogram[count] += 1
            ordered_collisions += count * (count-1)
            if count == 1:
                singleton[expected[0]] += 1
            if count % 2:
                candidate = from_bits([v % 2 for v in sums], radius)
                if (all(abs(x) <= radius for x in candidate)
                        and native(candidate) and energy(candidate, coupled) == grade
                        and trace_prefix(gauge, field_key(candidate), width) == bucket):
                    assert candidate in expected
                    success[candidate] += 1

    # For any nonzero key difference multiplication by a uniform nonzero
    # scalar visits every nonzero field element exactly once.
    kernel_size = BASE**(2-width)
    assert ordered_collisions == len(shell) * (len(shell)-1) * (kernel_size-1)
    for delta in gauges:
        assert sum(not any(trace_prefix(g, delta, width)) for g in gauges) == kernel_size-1
    acquisition = {w: Fraction(success[w], len(gauges)) for w in shell}
    for w, rho in acquisition.items():
        assert success[w] >= singleton[w]
        assert rho >= 1-Fraction((len(shell)-1)*(kernel_size-1), len(gauges))
    # Erase b by recomputing the trace prefix from (g,w). Projection of g on
    # its common uniform state gives unnormalized amplitudes rho_w/sqrt(#bins).
    marked = sum(acquisition.values()) / len(buckets)
    projected = sum(rho**2 for rho in acquisition.values()) / len(buckets)
    assert projected > 0 and projected <= marked
    overlap_squared = sum(acquisition.values())**2 / (
        len(shell) * sum(rho**2 for rho in acquisition.values()))
    print("  trace width", width, "bucket loads", dict(sorted(load_histogram.items())),
          "ordered collisions", ordered_collisions,
          "pair probability", Fraction(kernel_size-1, len(gauges)))
    print("    per-word common-register factors", dict(Counter(acquisition.values())),
          "marked", marked, "joint projection", projected,
          "uniform-shell fidelity", overlap_squared)
    print("    audited bit counts", bit_count*len(buckets)*len(gauges), "work", dict(work))


def main():
    assert (3 + 2*IMAGE_I) % BASE == 0 and IMAGE_I**2 % BASE == BASE-1
    # Nonsquare 5 makes X^2-5 irreducible over F_13.
    assert pow(IMAGE_I, (BASE-1)//2, BASE) == BASE-1
    assert all(x*x % BASE != IMAGE_I for x in range(BASE))
    assert pow(ROOT, 4, NATIVE_PRIME) == NATIVE_PRIME-1
    for coupled in (False, True):
        cap, grade, shell, work = first_shell(coupled)
        checked = direct_audit(cap, grade, shell, coupled)
        for word in shell:
            iword = rotation(rotation(word))
            multiple = tuple(3*x+2*y for x, y in zip(word, iword))
            assert energy(multiple, coupled) == BASE*grade
            assert field_key(multiple) == (0, 0) and native(multiple)
        print("metric", "q0+q0((1+X)f)" if coupled else "q0", "input cap", cap,
              "first energy", grade, "words", len(shell), "search", dict(work),
              "ordinary shell energies", sorted({energy(w, False) for w in shell}),
              "independent full-box words", checked)
        for width in (1, 2):
            prefix_replay(width, grade, shell, coupled)


if __name__ == "__main__":
    main()
