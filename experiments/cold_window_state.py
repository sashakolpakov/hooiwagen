"""Exact finite audit of a cold, distinct-label native window state.

The input is a degree-four prime, two child caps, a parent cap, and b>=1.
A projected residue r of canonical cost c has tags 0<=t<2**(b*(B-c)).
Uniform visible pairs (r,t), followed by conditional Hadamards on t, give
amplitudes proportional to 2**(-b*c/2) on distinct projected residues.

Bucket acquisition uses only the left child ball and exact right prices,
as in projected_window_state.py. It never lists the tag intervals. A
floor-sum counter and prefix search price their odd multiply-shift hashes.
The large run has 160 tag bits. Independent word/tag and normalization
audits run AFTER both acquisitions. This is a classical probability and
arithmetic replay, not a quantum-hardware implementation or a growing-
dimension bucket-feasibility theorem.
"""

from collections import Counter
from dataclasses import asdict, dataclass
from fractions import Fraction
from random import Random

from projected_window_state import canonical_probabilities
from tower_seed import ball, energy, evaluate, interleave, right_completions


@dataclass
class Work:
    bucket_calls: int = 0
    left_records: int = 0
    residue_prices: int = 0
    right_tails: int = 0
    interval_counts: int = 0
    floor_sums: int = 0
    euclidean_steps: int = 0
    nonempty_tag_searches: int = 0


def floor_sum(length, modulus, step, offset, work):
    """Sum floor((step*i+offset)/modulus), allowing negative inputs."""
    work.floor_sums += 1
    quotient, step = divmod(step, modulus)
    total = quotient * length * (length - 1) // 2
    quotient, offset = divmod(offset, modulus)
    total += quotient * length
    while True:
        work.euclidean_steps += 1
        quotient, step = divmod(step, modulus)
        total += quotient * length * (length - 1) // 2
        quotient, offset = divmod(offset, modulus)
        total += quotient * length
        top = step * length + offset
        if top < modulus:
            return total
        length, offset = divmod(top, modulus)
        modulus, step = step, modulus


def interval_count(length, modulus, step, offset, lower, upper, work):
    """Count i<length whose modular progression is in [lower,upper]."""
    work.interval_counts += 1

    def less(bound):
        return floor_sum(length, modulus, step, offset, work) - floor_sum(
            length, modulus, step, offset - bound, work
        )

    return less(upper + 1) - less(lower)


def first_hit(length, modulus, step, offset, lower, upper, work):
    """Find the least tag by O(log(length)) exact prefix counts."""
    if not interval_count(length, modulus, step, offset, lower, upper, work):
        return None
    work.nonempty_tag_searches += 1
    low, high = 0, length - 1
    while low < high:
        middle = (low + high) // 2
        if interval_count(middle + 1, modulus, step, offset, lower, upper, work):
            high = middle
        else:
            low = middle + 1
    assert lower <= (step * low + offset) % modulus <= upper
    return low


def next_power(value):
    return 1 << (value - 1).bit_length()


def norm_lower_bound(n, prime):
    """Nonzero native f has integer q(f) with q(f)**n >= prime**2."""
    low, high = 0, 1
    while high**n < prime * prime:
        high *= 2
    while low < high:
        middle = (low + high) // 2
        if middle**n >= prime * prime:
            high = middle
        else:
            low = middle + 1
    return low


@dataclass(frozen=True)
class Hit:
    key: int
    residue: int
    tag: int
    word: tuple


class ColdWindow:
    def __init__(self, n, prime, root, left_cap, right_cap, parent_cap, cold_bits):
        assert n % 2 == 0 and cold_bits >= 1
        assert pow(root, n, prime) == prime - 1
        self.n, self.prime, self.root = n, prime, root
        self.left_cap, self.right_cap = left_cap, right_cap
        self.parent_cap, self.cold_bits = parent_cap, cold_bits
        self.half_root = root * root % prime
        self.lower = norm_lower_bound(n, prime)
        self.tag_bits = cold_bits * max(0, parent_cap - self.lower)
        self.tag_limit = 1 << self.tag_bits
        self.modulus = next_power(64 * prime * self.tag_limit)
        # This bound uses no shared-label count or winning cost.
        self.count = next_power(4 * (prime - 1) * self.tag_limit)
        self.left = sorted(
            (evaluate(word, self.half_root, prime), energy(word), word)
            for word in ball(n // 2, left_cap)
        )
        self.work = Work()
        self.queries = []

    def bucket(self, seed, key):
        multiplier, shift = seed
        return ((multiplier * key + shift) % self.modulus) // (
            self.modulus // self.count
        )

    def draw_seed(self, rng):
        return (
            2 * rng.randrange(self.modulus // 2) + 1,
            rng.randrange(self.modulus),
        )

    def query(self, seed, index):
        """Least packed r+p*t in a bucket, including its canonical lift."""
        self.work.bucket_calls += 1
        width = self.modulus // self.count
        lower, upper = index * width, (index + 1) * width - 1
        multiplier, shift = seed
        best, previous = None, None
        for residue, left_cost, left in self.left:
            self.work.left_records += 1
            if not residue or residue == previous:
                continue
            previous = residue
            remaining = min(self.right_cap, self.parent_cap - left_cost)
            if remaining < 0:
                continue
            self.work.residue_prices += 1
            right, tails = right_completions(left, self.root, self.prime, remaining)
            self.work.right_tails += tails
            if not right:
                continue
            chosen = min(right, key=lambda word: (energy(word), word))
            word = interleave(left, chosen)
            cost = energy(word)
            tags = 1 << (self.cold_bits * (self.parent_cap - cost))
            if best is not None:
                tags = min(tags, (best.key - 1 - residue) // self.prime + 1)
            if tags <= 0:
                continue
            tag = first_hit(
                tags,
                self.modulus,
                multiplier * self.prime,
                multiplier * residue + shift,
                lower,
                upper,
                self.work,
            )
            if tag is not None:
                best = Hit(residue + self.prime * tag, residue, tag, word)
        self.queries.append((seed, index, best))
        return best


def acquire(window, outcomes, tables, rng):
    """Classical sampling of the actual first-success-table branch."""
    accepted, proposals = [], 0
    while len(accepted) < outcomes and proposals < 16384:
        proposals += 1
        seeds = [window.draw_seed(rng) for _ in range(tables)]
        table = rng.randrange(tables)
        hit = window.query(seeds[table], rng.randrange(window.count))
        if hit is None:
            continue
        earlier = (
            window.query(seed, window.bucket(seed, hit.key)) for seed in seeds[:table]
        )
        if any(other is not None and other.key == hit.key for other in earlier):
            continue
        assert evaluate(hit.word, window.root, window.prime) == 0
        assert energy(hit.word) <= window.parent_cap
        accepted.append(hit)
    assert len(accepted) == outcomes, "prescribed proposal budget exhausted"
    return accepted, proposals


def independent_reference(window):
    """Audit only: enumerate both child balls and every compatible pair."""
    left = list(ball(window.n // 2, window.left_cap))
    right = list(ball(window.n // 2, window.right_cap))
    words, pairs = {}, 0
    for x in left:
        residue = evaluate(x, window.half_root, window.prime)
        if not residue:
            continue
        for y in right:
            word = interleave(x, y)
            if energy(word) <= window.parent_cap and not evaluate(
                word, window.root, window.prime
            ):
                pairs += 1
                old = words.get(residue)
                if old is None or (energy(word), word) < (energy(old), old):
                    words[residue] = word
    return words, pairs


def arithmetic_checks():
    work = Work()
    rng = Random(271828)
    for _ in range(1500):
        modulus = rng.randrange(2, 40)
        length = rng.randrange(20)
        step, offset = rng.randrange(-50, 70), rng.randrange(-70, 70)
        lower = rng.randrange(modulus)
        upper = rng.randrange(lower, modulus)
        direct = [
            i for i in range(length) if lower <= (step * i + offset) % modulus <= upper
        ]
        assert interval_count(length, modulus, step, offset, lower, upper, work) == len(
            direct
        )
        assert first_hit(length, modulus, step, offset, lower, upper, work) == (
            direct[0] if direct else None
        )
    return work.floor_sums


def audit_small(window, reference, tables):
    visible = sorted(
        residue + window.prime * tag
        for residue, word in reference.items()
        for tag in range(1 << (window.cold_bits * (window.parent_cap - energy(word))))
    )
    for seed, index, actual in window.queries:
        candidates = [key for key in visible if window.bucket(seed, key) == index]
        assert (actual.key if actual else None) == (
            min(candidates) if candidates else None
        )
        if actual:
            assert actual.word == reference[actual.residue]
    probabilities = canonical_probabilities(visible, window.modulus, window.count)
    survives = [1 - (1 - value) ** tables for value in probabilities]
    gamma = sum(survives) / len(visible)
    herald = sum(survives) / (tables * window.count)
    minimum = min(map(energy, reference.values()))
    good = sum(
        weight
        for key, weight in zip(visible, survives)
        if energy(reference[key % window.prime]) == minimum
    )
    assert min(probabilities) >= Fraction(1, 2)
    assert gamma >= 1 - Fraction(1, 2**tables)
    # The ideal tag unpreparation is exact, not a tag postselection.
    for word in reference.values():
        bits = window.cold_bits * (window.parent_cap - energy(word))
        for output in range(1 << bits):
            walsh = sum(
                (-1) ** ((output & tag).bit_count() % 2) for tag in range(1 << bits)
            )
            assert walsh == ((1 << bits) if output == 0 else 0)
    return len(visible), gamma, herald, good / sum(survives)


def audit_large(window, reference):
    """Certify query minimality by interval counts, never by listing tags."""
    work = Work()
    for seed, index, hit in window.queries:
        width = window.modulus // window.count
        lower, upper = index * width, (index + 1) * width - 1
        for residue, word in reference.items():
            tags = 1 << (window.cold_bits * (window.parent_cap - energy(word)))
            if hit:
                tags = min(tags, max(0, (hit.key - 1 - residue) // window.prime + 1))
            assert (
                interval_count(
                    tags,
                    window.modulus,
                    seed[0] * window.prime,
                    seed[0] * residue + seed[1],
                    lower,
                    upper,
                    work,
                )
                == 0
            )
        if hit:
            assert hit.word == reference[hit.residue]
            assert window.bucket(seed, hit.key) == index
    return work.floor_sums


def main():
    arithmetic_calls = arithmetic_checks()
    tables = 4
    # Fixed input menu: no winning residue or minimum word is supplied.
    small = ColdWindow(4, 17, 2, 5, 5, 7, 1)
    large = ColdWindow(4, 17, 2, 5, 5, 7, 80)
    samples, proposals = acquire(small, 16, tables, Random(170201))
    large_samples, large_proposals = acquire(large, 1, tables, Random(170280))
    small_work, large_work = asdict(small.work), asdict(large.work)

    # All normalization and minimum information is acquired below this line.
    reference, pairs = independent_reference(small)
    large_reference, _ = independent_reference(large)
    assert reference == large_reference
    levels = Counter(energy(word) for word in reference.values())
    assert levels == {5: 8, 7: 8}, "genuinely mixed two-energy fixture"
    minimum = min(levels)
    truth = [
        word
        for word in ball(small.n, minimum)
        if any(word) and not evaluate(word, small.root, small.prime)
    ]
    assert min(map(energy, truth)) == minimum
    assert all(energy(hit.word) == energy(reference[hit.residue]) for hit in samples)
    visible, gamma, herald, minimum_probability = audit_small(small, reference, tables)
    large_audit_calls = audit_large(large, reference)
    tag_counts = {
        residue: 1 << (large.cold_bits * (large.parent_cap - energy(word)))
        for residue, word in reference.items()
    }
    total = sum(tag_counts.values())
    cold_minimum = Fraction(
        sum(
            count
            for residue, count in tag_counts.items()
            if energy(reference[residue]) == minimum
        ),
        total,
    )
    assert small.count >= 4 * visible and large.count >= 4 * total
    assert large_samples[0].tag.bit_length() > 100

    print(
        "PASS: 1,500 independent modular interval/first-hit comparisons;",
        arithmetic_calls,
        "floor sums",
    )
    print(
        "input n=4 p=17 root=2; child caps=(5,5), parent cap=7; input-only norm lower bound=5"
    )
    print(
        "no occupancy calibration or optimized hash seed; K uses the input upper bound on tags"
    )
    print(
        "audit:",
        dict(sorted(levels.items())),
        "canonical residue costs;",
        pairs,
        "compatible pairs;",
        len(truth),
        "global minima",
    )
    print(
        f"b=1: {visible} visible pairs, ideal cold minimum mass 4/5 (uniform residues: 1/2)"
    )
    print(
        f"four-table squared overlap {float(gamma):.12f}; herald {float(herald):.12f}; minimum mass {float(minimum_probability):.12f}"
    )
    print(
        f"16 measured branches in {proposals} proposals; acquisition work {small_work}"
    )
    print(
        f"b=80: max tag interval 2^{large.tag_bits}; returned tag has {large_samples[0].tag.bit_length()} bits"
    )
    print(
        f"one measured branch in {large_proposals} proposals; energy {energy(large_samples[0].word)}; acquisition work {large_work}"
    )
    print(
        f"large ideal cold minimum mass = {cold_minimum}; audit used {large_audit_calls} floor sums and zero explicit tags"
    )
    print(
        "conditional Hadamards clear the power-of-two tags; no large-tag or quantum-gate enumeration is claimed"
    )


if __name__ == "__main__":
    main()
