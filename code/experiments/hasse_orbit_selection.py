"""Count canonical signed-rotation representatives on native coefficient shells.

The repeated-root transfer returns an ordinary count and an integer-lift
character evaluation on each energy, score and marked-parity slice.  Exact
native membership is checked separately by enumeration in the small replay.
Run with Python 3.10 or later.  No third-party package is required.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import dataclass
from math import comb, gcd, isqrt
import json
from pathlib import Path


@dataclass(frozen=True)
class Instance:
    degree: int
    prime: int
    root: int
    cutoff: int


# This auxiliary field evaluates the ordinary INTEGER lift, not an order-p
# character. Counting and the two independent implementations use the same map.
EVALUATION_MODULUS = 65537
EVALUATION_BASE = 3


def update(table, key, count, value, modulus):
    old_count, old_value = table.get(key, (0, 0))
    table[key] = old_count + count, (old_value + value) % modulus


def local_tables(degree, cutoff, valuation, weights, masks, powers, base, modulus):
    radius = isqrt(cutoff)
    tables = []
    offsets = [valuation + (1 << j) for j in range(degree.bit_length() - 1)]
    for site in range(degree):
        # Lucas modulo two.  Every offset here is strictly below the degree.
        phase_bits = sum(1 << j for j, t in enumerate(offsets) if (site & t) == t)
        pivot = comb(site, valuation) % 4 if site >= valuation else 0
        table = {}
        for digit in range(-radius, radius + 1):
            bit = digit & 1
            mark = ((digit + radius) & masks[site]).bit_count() % 2
            key = (bit, digit * digit, weights[site] * digit,
                   phase_bits if bit else 0, (pivot * digit) % 4, mark)
            update(table, key, 1, pow(base, powers[site] * digit, modulus), modulus)
        tables.append(table)
    return tables


def merge(left, right, force_equal, cutoff, modulus):
    result = {}
    # The energy bound eliminates pairs before the score and mask convolution.
    right_by_energy = defaultdict(list)
    for key, value in right.items():
        right_by_energy[key[1]].append((key, value))
    for (bit, energy, score, phase, pivot, mark), (count, value) in left.items():
        for right_energy in range(cutoff - energy + 1):
            for right_key, (other_count, other_value) in right_by_energy.get(right_energy, ()):
                other_bit, _, other_score, other_phase, other_pivot, other_mark = right_key
                if force_equal and bit != other_bit:
                    continue
                next_bit = bit if force_equal else bit ^ other_bit
                next_key = (next_bit, energy + right_energy, score + other_score,
                            phase ^ other_phase, (pivot + other_pivot) % 4,
                            mark ^ other_mark)
                update(result, next_key, count * other_count,
                       value * other_value, modulus)
    return result


def canonical_slices(degree, cutoff, weights, masks, powers,
                     base=EVALUATION_BASE, modulus=EVALUATION_MODULUS):
    """Map (valuation, energy, score, mark) to (count, sum of base**V mod modulus).

    'powers' are integral lift coefficients, and masks mark the XOR of chosen
    local bits of digit + floor(sqrt(cutoff)).  The ring evaluation requires a
    unit base to accommodate negative digits. Fixed digit restrictions can be
    imposed at the local tables.
    """
    if degree < 2 or degree & (degree - 1) or cutoff < 0:
        raise ValueError("Require dyadic degree at least two and nonnegative cutoff")
    if any(len(row) != degree for row in (weights, masks, powers)):
        raise ValueError("Expected one score coefficient, bit mask and lift per site")
    if modulus < 2 or gcd(base, modulus) != 1:
        raise ValueError("The character base must be invertible modulo the modulus")
    result = {}
    for valuation in range(degree // 2):
        tables = local_tables(degree, cutoff, valuation, weights, masks, powers,
                              base, modulus)
        remaining = valuation
        while len(tables) > 1:
            half = len(tables) // 2
            force_equal = remaining >= half
            tables = [merge(tables[i], tables[i + half], force_equal, cutoff, modulus)
                      for i in range(half)]
            remaining %= half
        for (_, energy, score, phase, pivot, mark), (count, value) in tables[0].items():
            if phase == 0 and pivot == 1:
                update(result, (valuation, energy, score, mark), count, value, modulus)
    return result


def direct_chart(word):
    """Independent Taylor shift over Z by Horner's rule; no Plotkin or Lucas."""
    degree = len(word)
    coefficients = [0] * degree
    for digit in reversed(word):
        for j in range(degree - 1, 0, -1):
            coefficients[j] += coefficients[j - 1]
        coefficients[0] += digit
    valuation = next((j for j, a in enumerate(coefficients) if a % 2), degree)
    if valuation >= degree // 2 or coefficients[valuation] % 4 != 1:
        return None
    if any(coefficients[valuation + (1 << j)] % 2 for j in range(degree.bit_length() - 1)):
        return None
    return valuation


def integer_ball(degree, cutoff):
    word = [0] * degree

    def extend(site, remaining):
        if site == degree:
            yield tuple(word), cutoff - remaining
            return
        radius = isqrt(remaining)
        for digit in range(-radius, radius + 1):
            word[site] = digit
            yield from extend(site + 1, remaining - digit * digit)

    yield from extend(0, cutoff)


def rotations(word):
    for _ in range(2 * len(word)):
        yield word
        word = (-word[-1],) + word[:-1]


def binary_reduce(value, label, basis):
    """XOR column reduction, carrying a second binary vector of coefficients."""
    while value:
        pivot = value.bit_length() - 1
        if pivot not in basis:
            break
        vector, old_label = basis[pivot]
        value ^= vector
        label ^= old_label
    return value, label


def binary_image(columns, value):
    result = 0
    while value:
        bit = value & -value
        result ^= columns[bit.bit_length() - 1]
        value ^= bit
    return result


def hasse_functionals(action, degree):
    """Integral 0/1 lifts of the Hasse bits for an arbitrary additive basis."""
    size = len(action)
    if degree < 2 or degree & (degree - 1) or size == 0 or size % degree:
        raise ValueError("Incompatible rank and conductor degree")
    if any(len(row) != size for row in action):
        raise ValueError("The scalar action must be square")
    nilpotent = [(1 << j) ^ sum((action[i][j] % 2) << i for i in range(size))
                 for j in range(size)]
    basis = {}
    for col in nilpotent:
        reduced, _ = binary_reduce(col, 0, basis)
        if reduced:
            basis[reduced.bit_length()-1] = reduced, 0
    generators = []
    for j in range(size):
        reduced, _ = binary_reduce(1 << j, 0, basis)
        if reduced:
            generators.append(1 << j)
            basis[reduced.bit_length()-1] = reduced, 0
    if len(generators) * degree != size:
        raise ValueError("Unexpected rank of the quotient modulo 1+J")
    chains = {}
    for row, generator in enumerate(generators):
        col = generator
        for exponent in range(degree):
            label = 1 << (row * degree + exponent)
            reduced, coordinates = binary_reduce(col, label, chains)
            if not reduced:
                raise ValueError("Dependent nilpotent chains")
            chains[reduced.bit_length()-1] = reduced, coordinates
            col = binary_image(nilpotent, col)
        if col:
            raise ValueError("The nilpotent chain has incorrect length")
    inverse_columns = [binary_reduce(1 << j, 0, chains)[1] for j in range(size)]
    return [sum(((c >> i) & 1) << j for j, c in enumerate(inverse_columns))
            for i in range(size)]


def additive_chart(word, functionals, degree):
    size = len(functionals)
    parity = sum((b % 2) << i for i, b in enumerate(word))
    coefficients = [(row & parity).bit_count() % 2 for row in functionals]
    for v in range(degree // 2):
        for row in range(size // degree):
            pivot = row * degree + v
            if not coefficients[pivot]:
                continue
            if any(coefficients[pivot + (1 << j)] for j in range(degree.bit_length()-1)):
                return None
            integral_lift = sum(b for i, b in enumerate(word) if (functionals[pivot] >> i) & 1)
            return (v, row) if integral_lift % 4 == 1 else None
    return None


def matrix_vector(matrix, vector):
    return tuple(sum(a * b for a, b in zip(row, vector)) for row in matrix)


def nonfree_replay(directory):
    """Check the entire previously certified shell in the repository fixture."""
    data = json.loads((directory / "nonfree_class.json").read_text())
    shell = json.loads((directory / "nonfree_minima.json").read_text())
    degree = data["field_degree"]
    action = data["action"]
    gram = data["gram"]
    functional = hasse_functionals(action, degree)
    minimum = shell["minimum"]
    words = {tuple(x) for x in shell["all_minima"]}
    if not data["nonfree_over_cyclotomic_ring"] or len(words) != len(shell["all_minima"]):
        raise AssertionError("Invalid nonfree fixture or duplicate shell record")
    charts = defaultdict(int)
    remaining = set(words)
    while remaining:
        first = min(remaining)
        orbit = set()
        selected = []
        x = first
        for _ in range(2 * degree):
            energy = sum(a * b for a, b in zip(x, matrix_vector(gram, x)))
            if energy != minimum:
                raise AssertionError("Supplied word has the wrong physical energy")
            orbit.add(x)
            chart = additive_chart(x, functional, degree)
            if chart is not None:
                selected.append(chart)
            x = matrix_vector(action, x)
        if x != first or len(orbit) != 2 * degree or not orbit <= remaining or len(selected) != 1:
            raise AssertionError("Invalid signed orbit or canonical multiplicity")
        remaining.difference_update(orbit)
        charts[selected[0][0]] += 1
    return dict(degree=degree, rank=data["ring_rank"], minimum=minimum,
                native_minima=len(words), canonical_minima=sum(charts.values()),
                valuation_counts=dict(sorted(charts.items())),
                shell_source="repository's previously certified nonfree minimum list")


def replay(instance):
    n, p, root, cutoff = instance.degree, instance.prime, instance.root, instance.cutoff
    if pow(root, n, p) != p - 1 or p < 3 or any(p % d == 0 for d in range(2, isqrt(p)+1)):
        raise ValueError("The replay requires a primitive 2n-th root modulo an odd prime")
    powers = [pow(root, i, p) for i in range(n)]
    weights = [((3 * i + 1) % 7) - 3 for i in range(n)]
    masks = [((5 * i + 1) % 7) for i in range(n)]
    transfer = canonical_slices(n, cutoff, weights, masks, powers)
    direct = {}
    native = defaultdict(list)
    radius = isqrt(cutoff)
    ordinary_count = 0
    for word, energy in integer_ball(n, cutoff):
        ordinary_count += 1
        lift = sum(c * a for c, a in zip(word, powers))
        if energy and lift % p == 0:
            native[energy].append(word)
        valuation = direct_chart(word)
        if valuation is None:
            continue
        score = sum(c * w for c, w in zip(word, weights))
        mark = sum(((c + radius) & mask).bit_count()
                   for c, mask in zip(word, masks)) % 2
        update(direct, (valuation, energy, score, mark), 1,
               pow(EVALUATION_BASE, lift, EVALUATION_MODULUS), EVALUATION_MODULUS)
    if direct != transfer:
        raise AssertionError("The ordinary slice counts or character sums disagree")
    if not native:
        raise ValueError("Increase the replay cutoff to include a native word")
    optimum = min(native)
    unassigned = set(native[optimum])
    representatives = []
    while unassigned:
        orbit = set(rotations(min(unassigned)))
        if len(orbit) != 2*n or not orbit <= unassigned:
            raise AssertionError("Independent enumeration did not partition into free orbits")
        chosen = sorted(x for x in orbit if direct_chart(x) is not None)
        if len(chosen) != 1:
            raise AssertionError("The Hasse predicate must choose one representative")
        representatives.append(chosen[0])
        unassigned.difference_update(orbit)
    return dict(degree=n, prime=p, root=root, cutoff=cutoff,
                ordinary_words=ordinary_count, compared_slices=len(direct),
                minimum=optimum, native_minima=len(native[optimum]),
                canonical_minima=len(representatives),
                chosen=sorted(representatives))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nonfree-data", type=Path, metavar="EXPERIMENTS_DIR",
                        help="also replay the checked-in degree-32 nonfree shell")
    args = parser.parse_args()
    for fixture in (Instance(4, 17, 2, 5), Instance(8, 17, 3, 3),
                    Instance(8, 337, 191, 6), Instance(16, 257, 136, 3)):
        print(json.dumps(replay(fixture)))
    if args.nonfree_data is not None:
        print(json.dumps(nonfree_replay(args.nonfree_data)))
