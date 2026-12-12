"""Exact finite audit of coherent distinct-label preparation for two native children."""

from bisect import bisect_left, insort
from fractions import Fraction
from math import ceil, log
from random import Random

from tower_seed import ball, energy, evaluate, interleave, right_completions


class NativeWindow:
    def __init__(self, n, prime, root):
        self.n = n
        self.prime = prime
        self.root = root
        self.modulus = 1 << (64 * prime - 1).bit_length()
        self.half_root = root * root % prime
        self.bound = n
        # Only the ordinary left ball is materialized in this small replay.
        self.left = sorted(
            (evaluate(word, self.half_root, prime), energy(word), word)
            for word in ball(n // 2, self.bound) if any(word)
        )
        self.calls = 0
        self.right_tails = 0

    def bucket(self, seed, key, count):
        a, b = seed
        return ((a * key + b) % self.modulus) // (self.modulus // count)

    def draw_seed(self, rng):
        return 2 * rng.randrange(self.modulus // 2) + 1, rng.randrange(self.modulus)

    def query(self, seed, index, count):
        """Least nonzero shared label in this bucket; no joint-label table."""
        self.calls += 1
        previous = None
        for key, _, word in self.left:
            if not key or key == previous:
                continue
            previous = key
            if self.bucket(seed, key, count) != index:
                continue
            right, work = right_completions(word, self.root, self.prime, self.bound)
            self.right_tails += work
            if right:
                chosen = min(right, key=lambda y: (energy(y), y))
                return key, interleave(word, chosen)
        return None


def calibrate(window, rng, failure):
    scales = window.modulus.bit_length()
    repetitions = ceil(512 * log(2 * scales / failure))
    for exponent in range(scales):
        count = 1 << exponent
        hits = 0
        for _ in range(repetitions):
            seed = window.draw_seed(rng)
            hits += window.query(seed, rng.randrange(count), count) is not None
        if 8 * hits <= repetitions:
            return count
    raise RuntimeError("occupancy calibration exceeded the prescribed range")


def sample(window, count, tables, rng):
    seeds = [window.draw_seed(rng) for _ in range(tables)]
    table = rng.randrange(tables)
    result = window.query(seeds[table], rng.randrange(count), count)
    if result is None:
        return None
    key, word = result
    for earlier in seeds[:table]:
        earlier_key = window.query(earlier, window.bucket(earlier, key, count), count)
        if earlier_key is not None and earlier_key[0] == key:
            return None
    assert evaluate(word, window.root, window.prime) == 0
    return key, word


def canonical_probabilities(keys, modulus, count):
    """Audit only. Count successful offsets from adjacent smaller keys on the circle."""
    width = modulus // count
    numerators = [0] * len(keys)
    for multiplier in range(1, modulus, 2):
        earlier = []
        for i, key in enumerate(keys):
            position = key * multiplier % modulus
            if earlier:
                index = bisect_left(earlier, position)
                left = (position - earlier[index - 1]) % modulus
                right = (earlier[index % len(earlier)] - position) % modulus
                numerators[i] += max(0, min(width, left) - max(0, width - right))
            else:
                numerators[i] += width
            insort(earlier, position)
    return [Fraction(value, (modulus // 2) * width) for value in numerators]


def reference(window):
    """After preparation, independently enumerate both balls and every compatible pair."""
    halves = list(ball(window.n // 2, window.bound))
    groups = {}
    for word in halves:
        key = evaluate(word, window.half_root, window.prime)
        groups.setdefault(key, []).append(word)
    inv = pow(window.root, -1, window.prime)
    energies = {}
    total = 0
    for key, left in groups.items():
        right = groups.get(-key * inv % window.prime)
        if key and right:
            energies[key] = min(map(energy, left)) + min(map(energy, right))
            total += len(left) * len(right)
    return energies, total


def main():
    window = NativeWindow(8, 337, 191)
    rng = Random(338191)
    tables = 4
    # p-1 is an input-only upper bound on the number of nonzero visible labels.
    # The benchmark uses it directly. calibrate() is for cases with no comparable bound.
    count = 1 << (4 * (window.prime - 1) - 1).bit_length()
    sampled = []
    attempts = 0
    while len(sampled) < 64:
        attempts += 1
        result = sample(window, count, tables, rng)
        if result is not None:
            sampled.append(result)

    energies, total = reference(window)
    minimum = min(energies.values())
    assert not any(any(x) and not evaluate(x, window.root, window.prime)
                   for x in ball(window.n, minimum - 1))
    assert all(energy(word) == energies[key] for key, word in sampled)
    keys = sorted(energies)
    canonical = canonical_probabilities(keys, window.modulus, count)
    survives = [1 - (1 - probability) ** tables for probability in canonical]
    fidelity = sum(survives) / len(keys)
    acceptance = sum(survives) / (tables * count)
    good_weight = sum(weight for key, weight in zip(keys, survives)
                      if energies[key] == minimum)
    assert len(keys) == 256 and total == 304 and minimum == 6
    assert sum(value == minimum for value in energies.values()) == 16
    assert min(canonical) >= Fraction(1, 2)
    assert fidelity >= 1 - Fraction(1, 2 ** tables)
    # Direct all-hash cross-check of the adjacent-key counting routine.
    toy = [0, 1, 3, 6, 9]
    direct = [0] * len(toy)
    for a in range(1, 32, 2):
        for b in range(32):
            occupied = set()
            for i, x in enumerate(toy):
                bucket = ((a * x + b) % 32) // 8
                direct[i] += bucket not in occupied
                occupied.add(bucket)
    assert canonical_probabilities(toy, 32, 4) == [Fraction(x, 512) for x in direct]
    small_window = NativeWindow(4, 17, 2)
    calibrated = calibrate(small_window, Random(417), 0.02)
    small_labels, _ = reference(small_window)
    assert 4 * len(small_labels) <= calibrated < 64 * len(small_labels) / 3
    print(f"{len(keys)} distinct shared labels, {total} compatible pairs, "
          f"{sum(value == minimum for value in energies.values())} minimum labels")
    print(f"{count} buckets, {tables} tables, squared overlap {float(fidelity):.12f}, "
          f"heralding probability {float(acceptance):.9f}")
    print(f"conditional minimum probability {float(good_weight / sum(survives)):.9f}, "
          f"minimum {minimum}, ideal uniform probability 1/16")
    print(f"64 measured outcomes in {attempts} proposals, "
          f"{window.calls} bucket calls, {window.right_tails} right tails")
    print(f"independent calibration at p=17: {calibrated} buckets, "
          f"{small_window.calls} calls, {len(small_labels)} labels audited afterward")


if __name__ == "__main__":
    main()
