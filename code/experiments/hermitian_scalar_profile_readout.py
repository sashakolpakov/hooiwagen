"""Learn a native field line from one scalar quadratic histogram per query."""

from collections import Counter

from coordinate_profile_lift import lattice
from flint import arb, fmpq_poly
from foreign_pair_field_line import CAP, N, ball, residue
from native_mark_list_recovery import filter_weights, interpolate, series_roots
from native_parametric_direction_lift import short_vectors

SLOTS = 2
FIELD_DEGREE = N // SLOTS
TAG_LENGTH = SLOTS**2 * FIELD_DEGREE
MARK_PRIME = 131
Z = fmpq_poly([0, 1])
LOWER_MODULUS = Z**FIELD_DEGREE + 1


def marked_histograms(paths):
    lists = {}
    total = sum(weight for _, weight in paths)
    # Each true word may have probability below 1/4. A profile is the atom.
    for mark in range(1, MARK_PRIME):
        powers = [pow(mark, d, MARK_PRIME) for d in range(TAG_LENGTH + 1)]
        inverse_powers = [pow(mark, -d, MARK_PRIME) for d in range(FIELD_DEGREE)]
        masses = [arb(0) for _ in range(MARK_PRIME)]
        for physical, weight in paths:
            previous_a = 0
            previous_b = 0
            value = 0
            for d in range(FIELD_DEGREE):
                digit_block = physical[SLOTS * d : SLOTS * (d + 1)]
                a = sum(powers[FIELD_DEGREE * i] * x for i, x in enumerate(digit_block))
                b = sum(
                    powers[FIELD_DEGREE * SLOTS * i] * x
                    for i, x in enumerate(digit_block)
                )
                value += (
                    a * b
                    + a * powers[d] * previous_b
                    - b * powers[FIELD_DEGREE - d] * previous_a
                )
                previous_a = (previous_a + a * powers[d]) % MARK_PRIME
                previous_b = (previous_b + b * inverse_powers[d]) % MARK_PRIME
                value %= MARK_PRIME
            masses[value] += weight
        lists[mark] = []
        for digit, mass in enumerate(masses):
            gap = 8 * mass - total
            if gap > 0:
                lists[mark].append(digit)
            else:
                assert gap < 0
    return lists


def field_line_price(tag):
    columns = [
        tuple(
            fmpq_poly(list(tag[lo : lo + FIELD_DEGREE]))
            for lo in (j * SLOTS * FIELD_DEGREE, (j * SLOTS + 1) * FIELD_DEGREE)
        )
        for j in range(SLOTS)
    ]
    column = next((c for c in columns if any(c)), None)
    if column is None:
        return [], 0
    a, b = column
    if any((a * v - b * u) % LOWER_MODULUS for u, v in columns):
        return [], 0
    # Read an exact saturated rational kernel in the original interleaved coordinates.
    equations = [[] for _ in range(FIELD_DEGREE)]
    for i in range(N):
        quotient, slot = divmod(i, SLOTS)
        piece = (Z**quotient * (a if slot else -b)) % LOWER_MODULUS
        for j, equation in enumerate(equations):
            equation.append(int(piece[j]) if j < len(piece) else 0)
    basis = lattice(equations)
    assert len(basis) == FIELD_DEGREE
    return short_vectors(basis, CAP, stop_first=False)


def direct_profile(physical):
    coordinates = [fmpq_poly(list(physical[i::SLOTS])) for i in range(SLOTS)]
    conjugates = [
        fmpq_poly([word[0], *(-word[FIELD_DEGREE - j] for j in range(1, FIELD_DEGREE))])
        for word in (physical[i::SLOTS] for i in range(SLOTS))
    ]
    result = []
    for c in conjugates:
        for coordinate in coordinates:
            polynomial = (coordinate * c) % LOWER_MODULUS
            result.extend(
                int(polynomial[j]) if j < len(polynomial) else 0
                for j in range(FIELD_DEGREE)
            )
    return tuple(result)


def main():
    weights = filter_weights()
    paths = [
        (word, weights[residue(word)]) for energy, word in ball(CAP) if energy == CAP
    ]
    lists = marked_histograms(paths)
    field, polynomial, constraints, columns = interpolate(lists, TAG_LENGTH, MARK_PRIME)
    tags, widths = series_roots(field, polynomial, TAG_LENGTH, MARK_PRIME)

    replay = set()
    visited = 0
    for tag in tags:
        found, nodes = field_line_price(tag)
        replay.update(found)
        visited += nodes

    entire = {word for e, word in ball(CAP) if e and not residue(word)}
    assert len(entire) == 16 and all(sum(x * x for x in word) == CAP for word in entire)
    audited = Counter(direct_profile(word) for word in entire)
    assert len(tags) == len(audited) == 2 and set(tags) == set(audited)
    assert set(audited.values()) == {8} and replay == entire
    assert len(paths) == 5504
    print(
        f"{len(paths)} ungated physical paths; {len(entire)} independently verified minima"
    )
    print(
        f"{len(lists)} marked histograms, {constraints} entries, {columns} interpolation columns"
    )
    print(
        f"{len(tags)} quartic profiles, roots by coefficient {widths}; eight original minima per profile"
    )
    print(
        f"{visited} rank-four enumeration nodes, {len(replay)} verified shortest words"
    )


if __name__ == "__main__":
    main()
