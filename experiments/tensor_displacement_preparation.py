"""Exact accounting of a coherently corrected Gaussian source on a native ideal.

Run with Python 3. The source computes eight ternary digits of a supplied
mismatch. The exhaustive syndrome table and sphere search only audit the source.
"""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt, prod
from random import Random


N = 16
P = 65537
OMEGA = 2
HALF = N // 2
DIGITS = (-1, 0, 1)


def gaussian_numerators(radius):
    """Integer weights proportional to 2^(-x^2) on [-radius, radius]."""
    return {x: 1 << (radius * radius - x * x)
            for x in range(-radius, radius + 1)}


def right_syndrome(correction):
    return 2 * sum(value * 4**i for i, value in enumerate(correction)) % P


def decode(mismatch):
    half = mismatch * pow(2, -1, P) % P
    if half > P // 2:
        half -= P
    digits = []
    for _ in range(HALF):
        residue = half % 4
        if residue == 2:
            return None
        digit = -1 if residue == 3 else residue
        digits.append(digit)
        half = (half - digit) // 4
    return tuple(digits) if half == 0 else None


def physical_shell(cap):
    """Independent native sphere walk, including zero in the visited count."""
    word = [0] * N
    native = []
    visited = 0
    corrected_occupancy = Counter()

    def visit(i, energy, syndrome):
        nonlocal visited
        if i == N:
            visited += 1
            corrected_occupancy[sum(value != 0 for value in word[1::2])] += 1
            if energy and syndrome % P == 0:
                native.append((energy, tuple(word)))
            return
        bound = isqrt(cap - energy)
        for digit in range(-bound, bound + 1):
            word[i] = digit
            visit(i + 1, energy + digit * digit, syndrome + (digit << i))

    visit(0, 0, 0)
    return native, visited, corrected_occupancy


def aperture_tables(cap, supports):
    """Count completions with squared distance to the displacement box <= cap."""
    choices = []
    counts = [[0] * (cap + 1) for _ in range(N)] + [[1] * (cap + 1)]
    for i in range(N):
        padding = int(i in supports)
        limit = isqrt(cap) + padding
        choices.append([(v, max(0, abs(v) - padding)**2)
                        for v in range(-limit, limit + 1)])
    for i in reversed(range(N)):
        for budget in range(cap + 1):
            counts[i][budget] = sum(counts[i + 1][budget - cost]
                                    for _, cost in choices[i] if cost <= budget)
    return choices, counts


def aperture_rank(word, cap, choices, counts):
    rank = 0
    for i, digit in enumerate(word):
        for v, cost in choices[i]:
            if cost > cap:
                continue
            if v == digit:
                cap -= cost
                break
            rank += counts[i + 1][cap - cost]
        else:
            raise ValueError("word outside aperture")
    return rank


def aperture_unrank(rank, cap, choices, counts):
    if not 0 <= rank < counts[0][cap]:
        raise ValueError("rank outside aperture")
    word = []
    for i, alphabet in enumerate(choices):
        for v, cost in alphabet:
            if cost > cap:
                continue
            mass = counts[i + 1][cap - cost]
            if rank < mass:
                word.append(v)
                cap -= cost
                break
            rank -= mass
    return tuple(word)


def uniform_ball_control(cap, visited, occupancy, ground_count, dictionary_size):
    choices, counts = aperture_tables(cap, range(1, N, 2))
    aperture = counts[0][cap]
    # Independent combinatorial identity from the complete ordinary sphere.
    assert aperture == sum(count * 3**(HALF - occupied)
                           for occupied, count in occupancy.items())
    assert aperture_tables(cap, ())[1][0][cap] == visited
    rng = Random(P)
    ranks = [0, aperture - 1] + [rng.randrange(aperture) for _ in range(256)]
    for rank in ranks:
        word = aperture_unrank(rank, cap, choices, counts)
        assert len(word) == N and aperture_rank(word, cap, choices, counts) == rank
    plain = Fraction(ground_count, visited)
    clean = Fraction(ground_count * dictionary_size, aperture)
    assert aperture == 147910401 and clean / plain == Fraction(42496083, 5478163)
    print(f"uniform ball: {visited} base words, {aperture} dilation words,"
          f" {len(counts) * (cap + 1)} DP counts, {len(ranks)} rank/unrank checks")
    print(f"uniform ball ground probabilities: {plain} -> {clean}"
          f" = {float(clean):.14g}; gain {float(clean / plain):.12g}")


def syndrome_histogram(left, right):
    """Audit the total match flag under the full normalized input source."""
    histogram = [0] * P
    histogram[0] = 1
    updates = 0
    for site in range(N):
        alphabet = right if site % 2 else left
        next_histogram = [0] * P
        for digit, weight in alphabet.items():
            shift = (digit << site) % P
            for key, count in enumerate(histogram):
                if count:
                    next_histogram[(key + shift) % P] += weight * count
                    updates += 1
        histogram = next_histogram
    return histogram, updates


def nested_mixed_metric_control():
    """Two successive syndromes with one final projection on both registers."""
    def energy(u, v):
        return u*u + u*v + v*v

    def admissible(u, v):
        return u % 3 == 0 and (u // 3 + v) % 5 == 0

    # (3, -1) is an input basis word in the final lattice.
    cap = energy(3, -1)
    # Q >= 3u^2/4 and Q >= 3v^2/4, with one padding digit on each axis.
    radius = isqrt(4 * cap // 3) + 1
    box = range(-radius, radius + 1)
    raw_energy = {}
    histories = {}
    amplitudes = Counter()
    for u, v in product(box, repeat=2):
        raw_energy[u, v] = energy(u, v)
        c = (u + 1) % 3 - 1
        u1 = u - c
        d = (u1 // 3 + v + 2) % 5 - 2
        if d not in DIGITS:
            continue
        word = u1, v - d
        assert admissible(*word)
        histories.setdefault(word, set()).add((c, d))
        amplitudes[word] += Fraction(1, 2**(energy(u, v) + c*c + d*d))
    normalizer = sum(Fraction(1, 4**q) for q in raw_energy.values())
    soft_norms = sum(Fraction(1, 4**(c*c)) for c in DIGITS)**2
    assert sum(a*a for a in amplitudes.values()) <= normalizer * soft_norms
    ground = [word for word, q in raw_energy.items()
              if admissible(*word) and 0 < q <= cap]
    assert sorted(ground) == [(-3, 1), (3, -1)]
    for u, v in ground + [(0, 0)]:
        assert histories[u, v] == set(product(DIGITS, repeat=2))
        inverse_sum = sum(Fraction(1, 2**(energy(u + c, v + d) + c*c + d*d))
                          for c, d in product(DIGITS, repeat=2))
        assert inverse_sum == amplitudes[u, v]
        assert inverse_sum**2 * 4**energy(u, v) >= soft_norms**2
    plain = sum(Fraction(1, 4**energy(*z)) for z in ground) / normalizer
    clean = sum(amplitudes[z]**2 for z in ground) / (normalizer * soft_norms)
    print(f"two-check mixed metric: {len(raw_energy)} raw words,"
          f" {sum(map(len, histories.values()))} compatible histories,"
          f" {len(ground)} ground words, energy {cap}")
    print(f"two-check pointwise guarantee {soft_norms};"
          f" actual ground gain {clean / plain} = {float(clean / plain):.12g}")


def main():
    assert pow(OMEGA, N, P) == P - 1
    cap = OMEGA**2 + 1  # Input supplies the native incumbent X - omega.
    radius = isqrt(cap)
    left = gaussian_numerators(radius)
    right = gaussian_numerators(radius + 1)
    denominator = (sum(left.values()) * sum(right.values()))**HALF

    # Conditional erasure uses only the corrected digit's three possible shifts.
    def local_mass(y):
        return sum(right.get(y + shift, 0) for shift in DIGITS)

    # Check clipped edge cases and normalization without lattice data.
    outer_radius = radius + 2
    assert sum(local_mass(i) for i in range(-outer_radius, outer_radius + 1)
               ) == 3 * sum(right.values())
    assert local_mass(outer_radius) == right[radius + 1]

    by_key = {right_syndrome(c): c for c in product(DIGITS, repeat=HALF)}
    assert len(by_key) == 3**HALF
    assert all(decode(d) == by_key.get(d) for d in range(P))

    native, visited, occupancy = physical_shell(cap)
    minimum = min(energy for energy, _ in native)
    ground = [word for energy, word in native if energy == minimum]
    plain_numerator = corrected_numerator = 0
    gains = Counter()
    explicit_correction_checks = 0
    for word in ground:
        x, y = word[::2], word[1::2]
        left_weight = prod(left[digit] for digit in x)
        plain = left_weight * prod(right[digit] for digit in y)
        corrected = left_weight * prod(local_mass(digit) for digit in y)
        # Independent test of the normalization of the postcorrection register.
        direct_sum = 0
        for mismatch, correction in by_key.items():
            old_y = tuple(digit + shift for digit, shift in zip(y, correction))
            assert (sum(digit * 4**i for i, digit in enumerate(x))
                    + right_syndrome(old_y)) % P == mismatch
            assert (sum(digit**2 for digit in x)
                    + sum(max(0, abs(digit) - 1)**2 for digit in old_y) <= cap)
            direct_sum += prod(right.get(digit, 0) for digit in old_y)
            explicit_correction_checks += 1
        assert corrected == left_weight * direct_sum
        gains[Fraction(corrected, plain)] += 1
        plain_numerator += plain
        corrected_numerator += corrected

    histogram, histogram_updates = syndrome_histogram(left, right)
    assert sum(histogram) == denominator
    accepted = sum(histogram[d] for d in by_key)
    assert corrected_numerator <= accepted
    base_mass = Fraction(plain_numerator, denominator)
    clean_mass = Fraction(corrected_numerator, denominator)
    assert (visited, minimum, len(ground)) == (174881, 5, 32)
    assert gains == {400: 16, 1156: 16}
    assert clean_mass / base_mass == 778
    print(f"n={N} p={P} omega={OMEGA} incumbent={cap}")
    print(f"source: 8 base-four steps and 8 conditional ternary erasures")
    print(f"audit: {P} decoder inputs, {len(by_key)} accepted displacements")
    print(f"audit: {visited} physical words, minimum {minimum}, {len(ground)} minimizers")
    print(f"audit: {explicit_correction_checks} inverse weights, {histogram_updates} histogram updates")
    print(f"pointwise gains: {dict(sorted(gains.items()))}")
    print(f"naive joint ground probability: {base_mass} = {float(base_mass):.14g}")
    print(f"clean joint ground probability: {clean_mass} = {float(clean_mass):.14g}")
    print(f"clean/naive: {clean_mass / base_mass}")
    print(f"unrestricted correction flag: {Fraction(accepted, denominator)}"
          f" = {float(Fraction(accepted, denominator)):.14g}")
    print(f"ground given flag: {Fraction(corrected_numerator, accepted)}"
          f" = {float(Fraction(corrected_numerator, accepted)):.14g}")
    uniform_ball_control(cap, visited, occupancy, len(ground), len(by_key))
    nested_mixed_metric_control()


if __name__ == "__main__":
    main()
