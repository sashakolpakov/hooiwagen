"""Check the stabilized depth period using actual degree-eight native phases.

Run directly with python-flint (and the dependencies of conductor_projection_cover).
The fixed split prime is 337, its root is 191 and the tag is 2+X. Both one- and
two-generator groups are obtained from native LLL rows. All original native
words of squared energy at most seven enter the comparison. The small working
precisions test the local arithmetic, independently of any decoding radius.

For depth s=2c+u with u=0,1 take L=2^(c+k) and modulus L^2. Form F=C+Lf at
the native center C=2+X modulo L^2. Apply s multiplicative Galois differences
to (F/bar F)/(C/bar C), subtract one and divide by 2^(2c+k). On the odd sites
the additive operator (1-sigma_5)^2 equals -2 sigma_5. The normalized even
contributions at sites 2,6 vanish once c reaches k. Each arithmetical supplier
is a/tau(a), with a=(p+4v)/(p+4 bar v) and tau(X)=-X. The replay recovers
their actual group intersection with the required congruence layer.
"""

import argparse
import json
from collections import Counter

from flint import fmpz_mat

from conductor_projection_cover import list_coefficients
from conductor_quotient_proposals import combination, gram_matrix
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from packed_phase_subgroups import conjugate, ring_product, sigma_five


def ring_power(value, exponent, modulus):
    result = [1] + [0] * (len(value) - 1)
    while exponent:
        if exponent & 1:
            result = ring_product(result, value, modulus)
        value = ring_product(value, value, modulus)
        exponent //= 2
    return result


def ring_inverse(value, modulus):
    n = len(value)
    one = [1] + [0] * (n - 1)
    # A unit has n-th power one in F_2[X]/(X+1)^n.
    inverse = ring_power(value, n - 1, 2)
    bits = 1
    while 2**bits < modulus:
        bits *= 2
        precision = min(2**bits, modulus)
        current = ring_product(value, inverse, precision)
        correction = [2 * e - x for e, x in zip(one, current)]
        inverse = ring_product(inverse, correction, precision)
    assert ring_product(value, inverse, modulus) == one
    return inverse


def tau(value):
    return [x if j % 2 == 0 else -x for j, x in enumerate(value)]


def supplier(row, prime, modulus):
    word = [4 * x for x in row]
    word[0] += prime
    a = ring_product(word, ring_inverse(conjugate(word), modulus), modulus)
    return ring_product(a, ring_inverse(tau(a), modulus), modulus)


def digits(value, depth, modulus):
    quotient = []
    for j, x in enumerate(value):
        q, remainder = divmod(x - int(j == 0), 2**depth)
        assert remainder == 0
        quotient.append(q % modulus)
    return quotient


def deep_group(generators, depth, k):
    """Compute the exact congruence kernel by binary elimination at each bit."""
    n = len(generators[0])
    small = 2**k
    modulus = 2**depth * small
    one = [1] + [0] * (n - 1)
    active = generators
    for bit in range(2, depth):
        pivots = {}
        kernel = []
        for current in active:
            mask = sum(x << j for j, x in enumerate(digits(current, bit, 2)))
            while mask:
                lead = mask.bit_length() - 1
                if lead not in pivots:
                    pivots[lead] = (mask, current)
                    break
                row_mask, row_unit = pivots[lead]
                mask ^= row_mask
                current = ring_product(current, row_unit, modulus)
            if not mask and current != one:
                kernel.append(current)
        for _, pivot in pivots.values():
            square = ring_product(pivot, pivot, modulus)
            if square != one:
                kernel.append(square)
        active = kernel
    # At this depth, multiplication agrees with addition of the scaled digits.
    rows = [digits(value, depth, small) for value in active]
    rows.extend([small * int(j == i) for j in range(n)] for i in range(n))
    basis = [list(map(int, row)) for row in fmpz_mat(rows).hnf().tolist() if any(row)]
    order = small**n // abs(int(fmpz_mat(basis).det()))
    return basis, order


def belongs(vector, basis_inverse):
    solution = fmpz_mat([vector]) * basis_inverse
    return all(z.denominator == 1 for z in solution.entries())


def relative_phase(word, prime, omega, tag, level):
    modulus = level**2
    center = [tag, 1] + [0] * (len(word) - 2)
    center[0] += modulus * (-evaluate(center, omega, prime) * pow(modulus, -1, prime) % prime)
    shifted = [x + level * y for x, y in zip(center, word)]
    assert evaluate(center, omega, prime) == evaluate(shifted, omega, prime) == 0
    numerator = ring_product(shifted, conjugate(center), modulus)
    denominator = ring_product(center, conjugate(shifted), modulus)
    return ring_product(numerator, ring_inverse(denominator, modulus), modulus)


def square_zero_difference(phase, modulus):
    one = [1] + [0] * (len(phase) - 1)
    inverse_image = [2 * e - x for e, x in zip(one, sigma_five(phase))]
    return ring_product(phase, inverse_image, modulus)


def odd_cycle_formula(low, c, u, k):
    """In degree eight, W^2/2=-sigma_5 on odd sites, and W=2 at sites 2,6."""
    small = 2**k
    odd = [x if j % 2 else 0 for j, x in enumerate(low)]
    for _ in range(c):
        odd = [-y % small for y in sigma_five(odd)]
    for _ in range(u):
        odd = [(x - y) % small for x, y in zip(odd, sigma_five(odd))]
    for j in (2, 6):
        odd[j] = 2**(c + u) * low[j] % small
    return odd


def layer(words, source_rows, prime, omega, tag, k, c):
    small = 2**k
    level = 2**(c + k)
    depth = 2 * c + k
    modulus = level**2
    generators = [supplier(row, prime, modulus) for row in source_rows]
    bases, orders = [], []
    for count in range(1, len(generators) + 1):
        basis, order = deep_group(generators[:count], depth, k)
        bases.append(basis)
        orders.append(order)
    inverses = [fmpz_mat(basis).inv() for basis in bases]
    readings = {}
    membership = {}
    for index, word in enumerate(words):
        phase = relative_phase(word, prime, omega, tag, level)
        low = digits(phase, c + k, small)
        for _ in range(2 * c):
            phase = square_zero_difference(phase, modulus)
        for u in (0, 1):
            normalized = digits(phase, depth, small)
            assert normalized == odd_cycle_formula(low, c, u, k)
            readings[index, u] = tuple(normalized)
            for count, inverse in enumerate(inverses, start=1):
                membership[index, u, count] = belongs(normalized, inverse)
            phase = square_zero_difference(phase, modulus)
    return bases, orders, readings, membership


def replay():
    n, prime, omega, tag, bound = 8, 337, 191, 2, 7
    native = reduce_rows(native_basis(n, prime, omega), .99)
    word_coords, sphere_nodes = list_coefficients(gram_matrix(native), bound)
    words = sorted(combination(z, native) for z in word_coords)
    assert words and all(0 < energy(f) <= bound and evaluate(f, omega, prime) == 0 for f in words)

    sources = []
    masks = []
    provenance = []
    for number, row in enumerate(native, start=1):
        residue = digits(supplier(row, prime, 16), 3, 2)
        mask = sum(z << j for j, z in enumerate(residue))
        if mask and mask not in masks:
            sources.append(row)
            masks.append(mask)
            provenance.append(number)
        if len(sources) == 2:
            break
    assert len(sources) == 2

    results = []
    for k in (2, 3):
        first = k + 1
        period = 2**k
        # Every starting class occurs; each is compared with its own full-period repeat.
        accepted = Counter()
        all_values = set()
        checks = 0
        memberships = 0
        baseline = None
        for c in range(first, first + period):
            left = layer(words, sources, prime, omega, tag, k, c)
            right = layer(words, sources, prime, omega, tag, k, c + period)
            assert left == right
            if baseline is None:
                baseline = left[:2]
            assert left[:2] == baseline
            checks += len(left[2])
            memberships += len(left[3])
            all_values.update(left[2].values())
            for (_, u, cardinality), present in left[3].items():
                accepted[u, cardinality] += int(present)

        early = layer(words, sources, prime, omega, tag, k, 1)
        later = layer(words, sources, prime, omega, tag, k, 1 + period)
        changed = sum(value != later[2][key] for key, value in early[2].items())
        early_switches = sum(value != later[3][key] for key, value in early[3].items())
        assert baseline is not None
        assert changed > 0 and len(all_values) > 1
        assert all(order > 1 for order in baseline[1])
        results.append({
            'k': k, 'c_base': first, 'c_period': period,
            'paired_value_comparisons': checks, 'paired_membership_comparisons': memberships,
            'distinct_stable_readings': len(all_values), 'deep_group_orders': baseline[1],
            'accepted_by_u_and_generator_count': [
                {'u': u, 'generators': size, 'count': accepted[u, size]}
                for u in (0, 1) for size in (1, 2)
            ],
            'early_c': 1, 'early_changed_values': changed,
            'early_changed_memberships': early_switches,
        })
    return {
        'input': [n, prime, omega], 'tag': tag, 'energy_cap': bound,
        'native_word_count': len(words), 'sphere_nodes': sphere_nodes,
        'native_source_rows_one_based': provenance, 'source_leading_masks': masks,
        'results': results,
    }


def full_precision_quartic():
    """List the entire affordable native shell from one stabilized supplier."""
    prime, omega = 41, 3
    bound = 1 + omega**2
    tag = 2
    while tag**2 <= 16 * bound:
        tag *= 2
    k = 1 + 4 * (tag.bit_length() - 1)
    small = 1 << k
    c = k
    level = 1 << (c + k)
    depth = 2 * c + k
    modulus = level**2
    row = [-pow(omega, 3, prime), 0, 0, 1]
    assert evaluate(row, omega, prime) == 0
    h = supplier(row, prime, modulus)
    deep = ring_power(h, 1 << (depth - 3), modulus)
    step = digits(deep, depth, small)
    assert step[0] == step[2] == 0 and step[1] == step[3] and step[1] % 2
    hits = set()
    for exponent in range(small):
        reading = (exponent * step[1]) % small
        residual = reading
        coefficients = []
        for _ in range(4):
            digit = (residual + tag // 2) % tag - tag // 2
            coefficients.append(digit)
            residual = (residual - digit) // (-tag)
        z0, z1, z2, z3 = coefficients
        if (z0 + z2) % 2 or (z1 + z3) % 2:
            continue
        word = (-(z0 + z2) // 2, -(z1 + z3) // 2,
                (z0 - z2) // 2, (z1 - z3) // 2)
        if not (0 < energy(word) <= bound) or evaluate(word, omega, prime):
            continue
        phase = relative_phase(word, prime, omega, tag, level)
        for _ in range(c):
            phase = square_zero_difference(phase, modulus)
        if digits(phase, depth, small) == [0, reading, 0, reading]:
            hits.add(word)
    rows = native_basis(4, prime, omega)
    coordinates, nodes = list_coefficients(gram_matrix(rows), bound)
    expected = {tuple(combination(z, rows)) for z in coordinates if any(z)}
    assert hits == expected and hits
    best = min(hits, key=lambda word: (energy(word), word))
    return {'input': [4, prime, omega], 'native_bound': bound, 'tag': tag,
            'normalized_bits': k, 'tested_group_elements': small, 'words': len(hits),
            'minimum': energy(best), 'witness': best, 'independent_sphere_nodes': nodes}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full-precision', action='store_true',
                        help='run whole-word decoding at the proved quartic precision')
    options = parser.parse_args()
    print(json.dumps(full_precision_quartic() if options.full_precision else replay(), indent=2))
