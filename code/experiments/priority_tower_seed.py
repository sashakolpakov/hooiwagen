"""Exact replay of separate priority-bucket optimizers on an even/odd tower split.

The acquisition uses only each child's own finite ball and the common random
seed. The probability audit subsequently enumerates every odd multiplier and
counts all shifts and buckets exactly from the earlier labels on each circle.
Run with python3 experiments/priority_tower_seed.py (standard library).
"""

from bisect import bisect_left
from fractions import Fraction
from random import Random

from tower_seed import ball, energy, evaluate, interleave


class Child:
    def __init__(self, dimension, cap, prime, root, scale):
        self.rows = []
        for word in ball(dimension, cap):
            label = scale * evaluate(word, root, prime) % prime
            if label:
                self.rows.append((energy(word), label, word))
        self.rows.sort()
        self.calls = self.trials = 0

    def bucket(self, multiplier, shift, count, index, modulus):
        """Minimize (child energy, label, word) inside this one bucket."""
        self.calls += 1
        width = modulus // count
        for _, label, word in self.rows:
            self.trials += 1
            if ((multiplier * label + shift) % modulus) // width == index:
                return label, word
        return None

    def label_order(self):
        return list(dict.fromkeys(label for _, label, _ in self.rows))


def draw(left, right, modulus, rng):
    count = 1 << rng.randrange(modulus.bit_length())
    multiplier = 2 * rng.randrange(modulus // 2) + 1
    shift = rng.randrange(modulus)
    index = rng.randrange(count)
    arguments = multiplier, shift, count, index, modulus
    left_hit, right_hit = left.bucket(*arguments), right.bucket(*arguments)
    if left_hit and right_hit and left_hit[0] == right_hit[0]:
        return interleave(left_hit[1], right_hit[1])
    return None


def predecessor_distances(order, multiplier, modulus):
    """Distances to the closest earlier label on either side, cyclically."""
    seen = []
    distances = {}
    for label in order:
        position = multiplier * label % modulus
        index = bisect_left(seen, position)
        if seen:
            backward = (position - seen[index - 1]) % modulus
            forward = (seen[index % len(seen)] - position) % modulus
            distances[label] = backward, forward
        else:
            distances[label] = modulus, modulus
        seen.insert(index, position)
    return distances


def exact_masses(left, right, modulus):
    shared = sorted(set(left).intersection(right))
    widths = [modulus >> i for i in range(modulus.bit_length())]
    totals = {label: 0 for label in shared}
    for multiplier in range(1, modulus, 2):
        earlier_left = predecessor_distances(left, multiplier, modulus)
        earlier_right = predecessor_distances(right, multiplier, modulus)
        for label in shared:
            back, ahead = map(min, zip(earlier_left[label], earlier_right[label]))
            # For a bucket of width w, relative position k of this label must
            # satisfy 0 <= k < w, k < back, and k >= w-ahead. Choosing a
            # uniform shift and bucket gives each such position probability 1/Q.
            totals[label] += sum(max(0, min(w, back) - max(0, w - ahead))
                                 for w in widths)
    denominator = len(widths) * (modulus // 2) * modulus
    return {label: Fraction(value, denominator) for label, value in totals.items()}


def check_tiny_hash():
    left, right = [1, 3, 7, 4], [2, 7, 1, 4]
    modulus = 16
    direct = {r: Fraction() for r in set(left).intersection(right)}
    for exponent in range(modulus.bit_length()):
        count = 1 << exponent
        width = modulus // count
        weight = Fraction(1, modulus.bit_length() * (modulus // 2) * modulus * count)
        for a in range(1, modulus, 2):
            for b in range(modulus):
                for j in range(count):
                    def query(order):
                        return next((r for r in order if (a*r + b) % modulus // width == j),
                                    None)

                    l, r = query(left), query(right)
                    if l is not None and l == r:
                        direct[l] += weight
    assert exact_masses(left, right, modulus) == direct


def compare_ranks(left, right, masses, winning, levels):
    lrank = {r: i for i, r in enumerate(left, 1)}
    rrank = {r: i for i, r in enumerate(right, 1)}
    guarantee = {}
    for r, mass in masses.items():
        predecessors = set(left[:lrank[r] - 1]).union(right[:rrank[r] - 1])
        d = 1 + len(predecessors)
        guarantee[r] = Fraction(1, 16 * levels * d)
        assert mass >= guarantee[r] >= Fraction(1, 32 * levels * max(lrank[r], rrank[r]))
    ranks = [max(lrank[r], rrank[r]) for r in winning]
    # Uniform prefix marginals admit a coupling that matches their common
    # mass at every winning label. The upper bound allows all monotone marginals.
    attainable = max(Fraction(sum(rank <= t for rank in ranks), t) for t in set(ranks))
    upper = min(Fraction(1), sum(Fraction(1, rank) for rank in ranks))
    return sum(guarantee[r] for r in winning), attainable, upper


def main():
    check_tiny_hash()
    n, prime, root = 8, 337, 191
    assert pow(root, n, prime) == prime - 1
    modulus = 1 << (4 * prime - 1).bit_length()
    left = Child(n // 2, n, prime, root**2, 1)
    right = Child(n // 2, n, prime, root**2, -root)
    rng = Random(337191)
    attempts = 2048
    samples = []
    for _ in range(attempts):
        word = draw(left, right, modulus, rng)
        if word is not None:
            assert any(word) and not evaluate(word, root, prime)
            samples.append(word)

    # The exact pre-optimization distribution is computed BEFORE the audit
    # knows the winning energy or labels. No parent optimizer enters draw().
    lo, ro = left.label_order(), right.label_order()
    masses = exact_masses(lo, ro, modulus)
    assert samples
    upper_cap = min(map(energy, samples))
    native = [w for w in ball(n, upper_cap) if any(w) and not evaluate(w, root, prime)]
    minimum = min(map(energy, native))
    minima = {w for w in native if energy(w) == minimum}
    winning = {evaluate(w[::2], root**2, prime) for w in minima}
    assert len(minima) == len(winning) == 16 and minimum == 6
    assert winning <= masses.keys()
    # Rule out same-label representatives with a different original energy.
    for child in (left, right):
        first = {}
        for _, label, word in child.rows:
            first.setdefault(label, word)
        for w in minima:
            label = evaluate(w[::2], root**2, prime)
            assert first[label] == (w[::2] if child is left else w[1::2])

    mass = sum(masses[r] for r in winning)
    bound, attainable, upper = compare_ranks(lo, ro, masses, winning, modulus.bit_length())
    assert mass >= upper / (32 * modulus.bit_length())
    print(f"n={n}, p={prime}, omega={root}, caps={n}, Q={modulus}, "
          f"{modulus.bit_length()} scales, {modulus // 2} odd multipliers")
    print(f"child rows {len(left.rows)}/{len(right.rows)}, {len(lo)}/{len(ro)} labels, "
          f"{len(masses)} shared; acceptance={sum(masses.values())}")
    print(f"mu={minimum}, {len(winning)} minimum labels; unconditional mass={mass} "
          f"({float(mass):.9f}), priority lower bound={float(bound):.9f}")
    print(f"monotone-coupling optimum in [{float(attainable):.9f}, {float(upper):.9f}]")
    hits = sum(energy(w) == minimum for w in samples)
    print(f"PASS {attempts} input-only proposals, {len(samples)} accepted, {hits} minimum "
          f"hits; {left.calls + right.calls} child calls, {left.trials + right.trials} row tests")


if __name__ == "__main__":
    main()
