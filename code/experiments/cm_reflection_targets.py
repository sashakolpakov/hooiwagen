"""Price conjugation-fixed subspaces of a native prime lattice.

Run `python3 experiments/cm_reflection_targets.py` for (16, 1889, 31),
or supply degree, prime, and evaluation root. The input selects signed native
words with exactly n/2 nonzero coefficients as reflection centers. A center g
is retained when reflecting the native word p gives a nonintegral coefficient.
Each retained fixed space is searched through energy n/2 - 1. A separate
energy/residue DP checks the minimum after the search produces a candidate.

The default input and source rule were chosen during a study of its first
shell. The search takes no first-shell word, foreign prime or target phase as
input. The source enumeration can grow exponentially with n.
"""

import argparse
import json
from fractions import Fraction
from itertools import combinations, islice, product
from math import isqrt, lcm


DEFAULT_INPUT = (16, 1889, 31)


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def rotate(word):
    """Multiply by X modulo X^n + 1."""
    return (-word[-1],) + word[:-1]


def rotations(word):
    for _ in range(2 * len(word)):
        yield word
        word = rotate(word)


def conjugate(word):
    return (word[0],) + tuple(-x for x in reversed(word[1:]))


def multiply(left, right):
    n = len(left)
    coefficients = [0] * n
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            degree = i + j
            if degree < n:
                coefficients[degree] += x * y
            else:
                coefficients[degree - n] -= x * y
    return tuple(coefficients)


def fixed_equation(word, center, phase):
    """Return f*bar(g) - X^phase*g*bar(f) in physical coordinates."""
    left = multiply(word, conjugate(center))
    right = multiply(center, conjugate(word))
    if phase == 1:
        right = rotate(right)
    return tuple(a - b for a, b in zip(left, right))


def row_reduce(rows, columns):
    """Rational row reduction on the first columns; transform any appended column."""
    matrix = [list(map(Fraction, row)) for row in rows]
    pivots = []
    for col in range(columns):
        rank = len(pivots)
        pivot = next((i for i in range(rank, len(matrix)) if matrix[i][col]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        scale = matrix[rank][col]
        matrix[rank] = [x / scale for x in matrix[rank]]
        for i, row in enumerate(matrix):
            if i != rank and row[col]:
                scale = row[col]
                matrix[i] = [x - scale * y for x, y in zip(row, matrix[rank])]
        pivots.append(col)
    return matrix, pivots


def reflected_prime_denominator(center, prime):
    """Solve bar(g)*v = p*g. A denominator > 1 witnesses nonpreservation."""
    n = len(center)
    conjugate_center = conjugate(center)
    columns = islice(rotations(conjugate_center), n)
    target = tuple(prime * x for x in center)
    augmented = [list(row) + [value] for row, value in zip(zip(*columns), target)]
    reduced, pivots = row_reduce(augmented, n)
    assert len(pivots) == n
    image = tuple(row[-1] for row in reduced)
    assert multiply(conjugate_center, image) == target
    return lcm(*(x.denominator for x in image))


def source_menu(n, prime, powers):
    # Every signed rotation class with this support has a representative
    # with coefficient +1 at position zero.
    support = n // 2
    signs = list(product((-1, 1), repeat=support - 1))
    representatives = {}
    tried = 0
    native = 0
    for sites in combinations(range(1, n), support - 1):
        weights = tuple(powers[i] for i in sites)
        for digits in signs:
            tried += 1
            if (1 + dot(digits, weights)) % prime:
                continue
            native += 1
            coefficients = [0] * n
            coefficients[0] = 1
            for i, digit in zip(sites, digits):
                coefficients[i] = digit
            word = tuple(coefficients)
            representatives.setdefault(min(rotations(word)), word)
    return sorted(representatives.values()), tried, native


def fixed_space_lift(center, phase):
    """Return an integer matrix M and D with f = M u / D for free coordinates u."""
    n = len(center)
    columns = []
    for j in range(n):
        unit = tuple(int(i == j) for i in range(n))
        columns.append(fixed_equation(unit, center, phase))
    reduced, pivots = row_reduce(zip(*columns), n)
    pivot_rows = {j: reduced[i] for i, j in enumerate(pivots)}
    free = [j for j in range(n) if j not in pivot_rows]
    assert len(free) == n // 2
    lift = []
    for i in range(n):
        if i in pivot_rows:
            lift.append([-pivot_rows[i][j] for j in free])
        else:
            lift.append([Fraction(int(i == j)) for j in free])
    denominator = lcm(*(x.denominator for row in lift for x in row))
    return [[int(denominator * x) for x in row] for row in lift], denominator


def partial_words(weights, cap, modulus):
    def visit(index, word, energy, residue):
        if index == len(weights):
            yield word, energy, residue
            return
        radius = isqrt(cap - energy)
        for digit in range(-radius, radius + 1):
            new_residue = (residue + digit * weights[index]) % modulus
            yield from visit(index + 1, word + (digit,), energy + digit * digit, new_residue)

    return visit(0, (), 0, 0)


def price_fixed_space(center, phase, prime, powers, cap):
    lift, denominator = fixed_space_lift(center, phase)
    modulus = denominator * prime
    # The free coordinates occur in f itself, so their energy is <= cap.
    # For an integral f, (M u)(omega) = 0 mod D*p exactly when f is native.
    weights = [dot(powers, column) % modulus for column in zip(*lift)]
    split = len(weights) // 2
    buckets = {}
    built = 0
    for word, energy, residue in partial_words(weights[:split], cap, modulus):
        buckets.setdefault(residue, []).append((word, energy))
        built += 1
    best = None
    queried = 0
    matches = 0
    for right, right_energy, residue in partial_words(weights[split:], cap, modulus):
        queried += 1
        for left, left_energy in buckets.get(-residue % modulus, ()):
            if not 0 < left_energy + right_energy <= cap:
                continue
            matches += 1
            free_word = left + right
            scaled = [dot(row, free_word) for row in lift]
            if any(x % denominator for x in scaled):
                continue
            word = tuple(x // denominator for x in scaled)
            energy = dot(word, word)
            if energy <= cap:
                assert dot(word, powers) % prime == 0
                assert not any(fixed_equation(word, center, phase))
                candidate = (energy, word)
                if best is None or candidate < best:
                    best = candidate
    return best, (built, queried, matches)


def reference_minimum(n, prime, omega, cap):
    """Original residue DP, independent of the centers and fixed equations."""
    current = [{0}] + [set() for _ in range(cap)]
    updates = 0
    for i in range(n):
        following = [set() for _ in range(cap + 1)]
        weight = pow(omega, i, prime)
        for energy, residues in enumerate(current):
            radius = isqrt(cap - energy)
            for digit in range(-radius, radius + 1):
                target = following[energy + digit * digit]
                target.update((r + digit * weight) % prime for r in residues)
                updates += len(residues)
        current = following
    first = next((e for e in range(1, cap + 1) if 0 in current[e]), None)
    return first, updates


def binomial_relation(center, word):
    """Find r,j with g = X^r (1 + X^j) f, entirely after target selection."""
    for j, shifted in enumerate(rotations(word)):
        multiple = tuple(x + y for x, y in zip(word, shifted))
        for r, rotated in enumerate(rotations(multiple)):
            if rotated == center:
                return {"binomial_exponent": j, "rotation_exponent": r}
    return None


def long_replay(n, prime, omega):
    if n < 4 or n & (n - 1):
        raise ValueError("degree must be a power of two at least four")
    if prime < 3 or any(prime % d == 0 for d in range(2, isqrt(prime) + 1)):
        raise ValueError("expected an odd prime")
    if pow(omega, n, prime) != prime - 1:
        raise ValueError("the evaluation root must have order 2n modulo the prime")

    powers = [pow(omega, i, prime) for i in range(n)]
    centers, tried, native = source_menu(n, prime, powers)
    stats = {
        "native": (n, prime, omega),
        "source_energy": n // 2,
        "source_trials": tried,
        "native_sources": native,
        "center_orbits": len(centers),
        "nonpreserving_orbits": 0,
        "charts": 0,
        "left_words": 0,
        "right_words": 0,
        "short_congruent_pivot_tuples": 0,
        "improving_charts": 0,
    }
    best = None
    for center in centers:
        denominator = reflected_prime_denominator(center, prime)
        if denominator == 1:
            continue
        stats["nonpreserving_orbits"] += 1
        # Rotating f by X adds two to the phase exponent, preserving its
        # native congruence and norm. Both parity representatives suffice.
        for phase in range(2):
            candidate, (built, queried, matches) = price_fixed_space(
                center, phase, prime, powers, n // 2 - 1
            )
            stats["charts"] += 1
            stats["left_words"] += built
            stats["right_words"] += queried
            stats["short_congruent_pivot_tuples"] += matches
            if candidate is None:
                continue
            stats["improving_charts"] += 1
            energy, word = candidate
            ranked = (energy, center, phase, word, denominator)
            if best is None or ranked < best:
                best = ranked
    if best is None:
        return stats

    energy, center, phase, word, denominator = best
    reference, updates = reference_minimum(n, prime, omega, energy)
    assert reference is not None and reference <= energy
    stats.update(
        source=center, xi=phase, word=word, energy=energy,
        independent_minimum=reference, reference_operations=updates,
        denominator_of_reflected_p=denominator,
    )
    if (n, prime, omega) == DEFAULT_INPUT:
        assert energy == reference == 5 and denominator == 97 and dot(center, center) == 8
        relation = binomial_relation(center, word)
        assert relation == {"binomial_exponent": 7, "rotation_exponent": 28}
        stats["postselection_binomial"] = relation
    return stats


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", metavar="N", nargs="*", type=int, help="degree prime root")
    args = parser.parse_args()
    triple = args.native or DEFAULT_INPUT
    if len(triple) != 3:
        parser.error("pass degree prime root, or omit all three for the default replay")
    print(json.dumps(long_replay(*triple), indent=2))
