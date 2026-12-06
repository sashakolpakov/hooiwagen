"""Replay a common affine bucket on the two native children, with no prime table.

The selector prices whole intervals by exact two-coordinate enumeration.
After selection an independent exhaustive calculation checks the coherent
incidence state's mass and its overlap with the uniform canonical pair state.
"""

from collections import Counter
from fractions import Fraction
from math import ceil, isqrt, log
from random import Random


def child_words(energy):
    for x in range(-isqrt(energy), isqrt(energy) + 1):
        remaining = energy - x * x
        y = isqrt(remaining)
        if y * y == remaining:
            for z in sorted({-y, y}):
                yield x, z


class Child:
    def __init__(self, p, theta, scale, energy):
        self.p, self.theta, self.scale, self.energy = p, theta, scale, energy
        self.calls = self.trials = 0

    def label(self, word):
        x, y = word
        return self.scale * (x + self.theta * y) % self.p

    def interval(self, t, b, lo, hi):
        self.calls += 1
        for word in child_words(self.energy):
            self.trials += 1
            if lo <= (t * self.label(word) + b) % self.p < hi:
                return word
        return None


def estimate_union(left, right, rng, failure):
    p = left.p
    widths = [1 << i for i in range(p.bit_length())]
    samples = ceil(128 * log(2 * len(widths) / failure))
    upper = p
    for width in widths:
        occupied = 0
        for _ in range(samples):
            t, b = rng.randrange(1, p), rng.randrange(p)
            l = left.interval(t, b, 0, width)
            r = right.interval(t, b, 0, width)
            occupied += l is not None or r is not None
        q_high = Fraction(occupied, samples) + Fraction(1, 16)
        if q_high < 1:
            upper = min(upper, ceil(p * q_high / ((1 - q_high) * width)))
    return upper, samples


def bucket_width(p, upper, delta):
    limit = max(1, 1 + (delta * (p - 1)) // upper)
    return 1 << (limit.bit_length() - 1)


def draw_pair(left, right, width, rng):
    p = left.p
    buckets = (p + width - 1) // width
    for attempt in range(1, 10001):
        t, b = rng.randrange(1, p), rng.randrange(p)
        j = rng.randrange(buckets)
        lo, hi = j * width, min(p, (j + 1) * width)
        a, c = left.interval(t, b, lo, hi), right.interval(t, b, lo, hi)
        if a is None or c is None or left.label(a) != right.label(c):
            continue
        r = left.label(a)
        assert ((t * r + b) % p) // width == j
        return (a[0], c[0], a[1], c[1]), attempt
    raise RuntimeError("classical replay exhausted its trial budget")


def canonical(child):
    labels = {}
    for word in child_words(child.energy):
        labels.setdefault(child.label(word), word)
    return labels


def check_state(left, right, width, upper, delta):
    # Only the postcheck builds child label sets and traverses all affine
    # permutations. The selector used neither collection.
    p = left.p
    a, c = canonical(left), canonical(right)
    common, union = a.keys() & c.keys(), a.keys() | c.keys()
    assert len(union) <= upper
    buckets = (p + width - 1) // width
    sizes = Counter()
    crowded_hits = 0
    for t in range(1, p):
        for b in range(p):
            at, ct, counts = {}, {}, Counter()
            for r in union:
                j = ((t * r + b) % p) // width
                counts[j] += 1
                if r in a and (j not in at or a[r] < a[at[j]]):
                    at[j] = r
                if r in c and (j not in ct or c[r] < c[ct[j]]):
                    ct[j] = r
            hits = {r for j, r in at.items() if ct.get(j) == r}
            for r in common:
                j = ((t * r + b) % p) // width
                if counts[j] == 1:
                    assert r in hits
                elif r in hits:
                    crowded_hits += 1
            sizes[len(hits)] += 1
    matches = sum(k * v for k, v in sizes.items())
    hashes = p * (p - 1)
    success = Fraction(matches, hashes * buckets)
    squared_overlap = Fraction(matches, hashes * len(common))
    assert squared_overlap >= 1 - delta and len(sizes) > 1 and crowded_hits
    return len(union), len(common), success, squared_overlap, crowded_hits


def main():
    p, omega, n = 73, 10, 4
    assert pow(omega, n, p) == p - 1
    left = Child(p, omega**2, 1, n)
    right = Child(p, omega**2, -omega, n + 1)
    rng = Random(0)
    delta = Fraction(1, 2)
    upper, samples = estimate_union(left, right, rng, .01)
    width = bucket_width(p, upper, delta)
    word, attempts = draw_pair(left, right, width, rng)
    assert sum(x * omega**i for i, x in enumerate(word)) % p == 0
    norm = sum(x * x for x in word)
    assert norm == 2 * n + 1
    print(f"prepared basis sample {word}, energy {norm}, {attempts} classical trials")
    print(f"U upper {upper}, width {width}, {samples} draws per calibration width; "
          f"{left.calls + right.calls} child calls, {left.trials + right.trials} word trials")
    u, j, success, overlap, crowded = check_state(left, right, width, upper, delta)
    # Independent global check at this fixture, after the charged selection.
    minimal = min(e + f for e in range(norm + 1) for f in range(norm + 1 - e)
                  if e + f and any((x + omega*y + omega**2*z + omega**3*w) % p == 0
                                   for x, z in child_words(e) for y, w in child_words(f)))
    assert minimal == norm
    print(f"PASS postcheck U={u}, J={j}, acceptance={success}, squared overlap={overlap}, "
          f"crowded accepted incidences={crowded}, global minimum={minimal}")


if __name__ == "__main__":
    main()
