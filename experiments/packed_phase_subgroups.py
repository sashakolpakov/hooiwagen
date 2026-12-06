"""Search native preimages of square-zero phase subgroups using integer HNF.

The fixed degree-eight prime was selected after exploratory trials. The selector
uses the input basis alone to choose the generators. Only the post-search
controls inspect the original short shell. Requires python-flint.
"""

import json
from collections import Counter
from itertools import combinations
from math import factorial, isqrt

from flint import fmpz_mat

from conductor_quotient_proposals import (
    combination, gram_matrix, gram_minors, rows_to_ints, shortest_coefficients,
)
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from multiplicative_gaussian_replay import rotate
from native_support_sphere import sphere


def conjugate(word):
    return [word[0]] + [-x for x in word[:0:-1]]


def polarizations(word):
    bar = conjugate(word)
    real = [x + y for x, y in zip(word, bar)]
    imaginary = rotate([x - y for x, y in zip(word, bar)], -(len(word) // 2))
    return real, imaginary


def sigma_five(word):
    n = len(word)
    result = [0] * n
    for j, value in enumerate(word):
        quotient, site = divmod(5 * j, n)
        result[site] = -value if quotient % 2 else value
    return result


def additive_derivative(word, order):
    value = list(word)
    for _ in range(order):
        value = [x - y for x, y in zip(value, sigma_five(value))]
    return value


def real_digits(word):
    m = len(word) // 2
    assert word[m] == 0 and all(word[j] == -word[-j] for j in range(1, m))
    return list(word[:m])


def precision(n, bound, generators, order):
    # This also covers every vector in the retained LLL prefix. Exact GS and
    # Lovasz give norm at most 2^n sqrt(B) for each of its reduced basis rows.
    entry_bound = (1 << (n + order + 1)) * (isqrt(bound) + 1)
    size = generators + 1
    minor_coefficient_bound = (2**size) * factorial(size) * entry_bound**size
    tag = 1 << (2 * minor_coefficient_bound).bit_length()
    return tag, tag**(generators + 2)


def source_panels(native, order):
    menu = {}
    for row_number, row in enumerate(native, start=1):
        for name, pol in zip(('c', 'd'), polarizations(row)):
            vector = real_digits(additive_derivative(pol, order))
            if not any(vector):
                continue
            sign = 1 if next(x for x in vector if x) > 0 else -1
            key = tuple(sign * x for x in vector)
            menu.setdefault(key, {'native_row': row_number, 'polarization': name,
                                  'sign': sign, 'row_energy': energy(row)})
    return menu


def phase_row(word, tag, order):
    real, imaginary = polarizations(word)
    base = [tag * y - x for x, y in zip(real, imaginary)]
    return real_digits(additive_derivative(base, order))


def native_preimage(native, readings, generators, level):
    n = len(native)
    m = n // 2
    periods = [[level * int(i == j) for j in range(m)] for i in range(m)]
    target_rows = list(map(list, generators)) + periods
    target_hnf = rows_to_ints(fmpz_mat(target_rows).hnf())
    target_basis = fmpz_mat([row for row in target_hnf if any(row)])

    # First m columns carry the modular equation. Row HNF puts a basis of
    # its exact integral kernel in the bottom nonzero physical rows.
    stack = [reading + list(row) for reading, row in zip(readings, native)]
    stack += [row + [0] * n for row in target_rows]
    hnf = rows_to_ints(fmpz_mat(stack).hnf())
    image = fmpz_mat([row[:m] for row in hnf if any(row[:m])])
    kernel = [row[m:] for row in hnf if not any(row[:m]) and any(row[m:])]
    assert len(kernel) == n and image.nrows() == m
    native_det = abs(fmpz_mat(native).det())
    target_det = abs(target_basis.det())
    assert abs(fmpz_mat(kernel).det() * image.det()) == native_det * target_det
    group_order = int(level**m // target_det)
    return reduce_rows(kernel, .99), group_order, target_basis


def price_panel(native, readings, generators, level, bound):
    reduced, group_order, target_basis = native_preimage(native, readings, generators, level)
    gram = gram_matrix(reduced)
    _, minors = gram_minors(gram)
    prefix = max((j for j in range(1, len(minors)) if minors[j] <= bound * minors[j - 1]),
                 default=0)
    assert prefix <= 2 * len(generators) + 2
    if not prefix:
        return [], 1, prefix, group_order, target_basis
    coefficients, nodes = shortest_coefficients([row[:prefix] for row in gram[:prefix]], bound)
    words = [combination(values, reduced[:prefix]) for values in coefficients]
    return words, nodes, prefix, group_order, target_basis


def ring_product(left, right, modulus):
    n = len(left)
    result = [0] * n
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            degree = i + j
            result[degree % n] += x * y if degree < n else -x * y
    return [x % modulus for x in result]


def check_phase(word, prime, omega, tag, level, order, target_basis):
    n = len(word)
    modulus = level**2
    one = [1] + [0] * (n - 1)
    center = [tag] + [0] * (n - 1)
    center[n // 2] = 1
    center[0] += modulus * (-evaluate(center, omega, prime) * pow(modulus, -1, prime) % prime)
    shifted = [x + level * y for x, y in zip(center, word)]
    assert evaluate(center, omega, prime) == evaluate(shifted, omega, prime) == 0
    real, imaginary = polarizations(word)
    base = [tag * y - x for x, y in zip(real, imaginary)]
    inverse_scalar = pow(tag**2 + 1, -1, level)

    def normalized_phase(z):
        return [(a + level * inverse_scalar * b) % modulus
                for a, b in zip(one, rotate(z, n // 2))]

    phase = normalized_phase(base)
    denominator = ring_product(conjugate(shifted), center, modulus)
    numerator = ring_product(shifted, conjugate(center), modulus)
    assert ring_product(phase, denominator, modulus) == numerator
    for _ in range(order):
        # Every 1+x here has x^2=0, so (1+x)^-1=1-x.
        inverse_image = [(2 * e - x) % modulus for e, x in zip(one, sigma_five(phase))]
        phase = ring_product(phase, inverse_image, modulus)
    derivative = additive_derivative(base, order)
    assert phase == normalized_phase(derivative)
    digits = fmpz_mat([real_digits(derivative)])
    assert all(x.denominator == 1 for x in (digits * target_basis.inv()).entries())


def replay():
    n, prime, omega = 8, 1282529, 1200562
    generator_count, order = 2, 1
    native = reduce_rows(native_basis(n, prime, omega), .99)
    incumbent = min(map(energy, native))
    bound = incumbent - 1
    tag, level = precision(n, bound, generator_count, order)
    readings = [phase_row(row, tag, order) for row in native]
    menu = source_panels(native, order)
    prefixes = Counter()
    nodes = occupied = pair_trials = 0
    first = None
    best = incumbent
    for pair_trials, generators in enumerate(combinations(menu, generator_count), start=1):
        words, count, dimension, group_order, target_basis = price_panel(
            native, readings, generators, level, bound,
        )
        prefixes[dimension] += 1
        nodes += count
        occupied += int(bool(words))
        for word in words:
            assert 0 < energy(word) <= bound and evaluate(word, omega, prime) == 0
            check_phase(word, prime, omega, tag, level, order, target_basis)
            best = min(best, energy(word))
            if first is None:
                assert group_order.bit_count() == 1
                first = {'trial': pair_trials, 'generators': [menu[g] for g in generators],
                         'prefix_dimension': dimension, 'nodes_through_trial': nodes,
                         'group_order_log2': group_order.bit_length() - 1,
                         'witness': word, 'energy': energy(word)}

    single_hits = 0
    single_nodes = 0
    for generator in menu:
        words, count, _, _, _ = price_panel(native, readings, (generator,), level, bound)
        single_nodes += count
        single_hits += int(bool(words))
    # This separate comparison records any easy competing source on the same input.
    signs = sorted({tuple(sign * x for x in row) for row in native for sign in (-1, 1)})
    pair_difference = min(energy([x - y for x, y in zip(a, b)]) for a, b in combinations(signs, 2))
    smaller, lower_nodes, stopped = sphere(native, best - 1, None)
    assert first and best == 53 and smaller is None and not stopped
    return {'input': [n, prime, omega], 'derivative_order': order, 'lll_incumbent': incumbent,
            'search_bound': bound, 'tag_log2': tag.bit_length() - 1,
            'level_log2': level.bit_length() - 1, 'distinct_source_polarizations': len(menu),
            'pair_trials': pair_trials, 'occupied_pairs': occupied,
            'prefix_dimensions': dict(sorted(prefixes.items())), 'pair_sphere_nodes': nodes,
            'first_improvement': first, 'occupied_singles': single_hits,
            'singleton_sphere_nodes': single_nodes, 'signed_pair_difference_control': pair_difference,
            'certified_minimum': best, 'native_exclusion_nodes': lower_nodes}


if __name__ == '__main__':
    print(json.dumps(replay(), indent=2))
