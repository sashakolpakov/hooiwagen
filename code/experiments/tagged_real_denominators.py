"""Replay a numerator-free local denominator search on a selected native prime.

Run with python-flint and NumPy. The source rule, tag and fixture were chosen
after exploratory trials. Only the prime, root and rule enter the selector.
"""

import json
from collections import Counter
from itertools import combinations, product
from math import isqrt

import numpy as np
from flint import fmpz_mod_poly_ctx, nmod_mat

from conductor_quotient_proposals import combination, gram_matrix, shortest_coefficients
from real_affine_source_selector import (
    energy, evaluate, native_basis, real_prime_basis, reduce_rows, rotate, sphere,
)
from real_slope_cut_join import physical_real, real_coordinate_matrix


def local_inventory(real_basis, prime, ell, max_support):
    """Keep every supporting row set above each normalized partial profile."""
    n = len(real_basis[0])
    m = n // 2
    ring = fmpz_mod_poly_ctx(ell)
    mod_poly = ring([1] + [0] * (n - 1) + [1])
    x_minus_inverse = ring([0, 1] + [0] * (n - 3) + [1])
    rows = [ring(row) for row in real_basis]
    half = pow(2, -1, ell)
    profiles = {}
    work = Counter()
    for size in range(1, max_support + 1):
        for sites in combinations(range(m), size):
            support_mask = sum(1 << site for site in sites)
            for coefficients in product(range(1, ell), repeat=size):
                denominator = sum((c * rows[j] for j, c in zip(sites, coefficients)), ring([]))
                work['supplied'] += 1
                if denominator.gcd(mod_poly).degree() != 0:
                    continue
                work['units'] += 1
                raw = (prime * x_minus_inverse * denominator.inverse_mod(mod_poly)) % mod_poly
                key = (int(raw[m]) * half % ell,) + tuple(int(raw[j]) for j in range(2, m))
                record = (support_mask, coefficients, int(raw[1]))
                profiles.setdefault(key, []).append(record)
    work['partial_profiles'] = len(profiles)
    return profiles, dict(work)


def block_tables(n, tag, modulus, bound):
    """Tabulate local words by their actual partial-profile digits and energy."""
    m = n // 2
    groups = [((0, m), (0,)), ((m // 2, n - m // 2), (m // 2,))]
    for j in range(1, m // 2):
        sites = (j, n - j, m - j, m + j)
        digits = (m - j,) if j == 1 else (j, m - j)
        groups.append((sites, digits))

    tables = []
    assignments = 0
    for sites, digits in groups:
        buckets = {}
        for values in product(range(-isqrt(bound), isqrt(bound) + 1), repeat=len(sites)):
            assignments += 1
            cost = energy(values)
            if cost > bound:
                continue
            word = [0] * n
            for site, value in zip(sites, values):
                word[site] = value
            tagged = [x + tag * y for x, y in zip(word, rotate(word, m))]
            read = [tagged[j] + tagged[n - j] if j else tagged[m] for j in digits]
            key = sum((value % modulus) * modulus**d for d, value in enumerate(read))
            buckets.setdefault(key, []).append((cost, values))
        minimum = np.full(modulus**len(digits), bound + 1, dtype=np.int32)
        for key, choices in buckets.items():
            choices.sort()
            minimum[key] = choices[0][0]
        columns = tuple(j - 1 if j else 0 for j in digits)
        tables.append((sites, columns, buckets, minimum))
    return tables, assignments


def assemble(block_options, bound, n, prime, omega, work, common):
    """The suffix minima price all admitted physical words on this profile."""
    word = [0] * n
    suffix = [0] * (len(block_options) + 1)
    for index in range(len(block_options) - 1, -1, -1):
        choices = block_options[index][1]
        suffix[index] = suffix[index + 1] + choices[0][0]
    powers = [pow(omega, j, prime) for j in range(n)]

    def visit(index, spent, evaluation):
        work['physical_nodes'] += 1
        if index == len(block_options):
            if spent:
                work['nonzero_native_checks'] += 1
                if common:
                    work['common_native_checks'] += 1
                if evaluation % prime == 0:
                    assert energy(word) == spent and evaluate(word, omega, prime) == 0
                    yield tuple(word)
            return
        sites, choices = block_options[index]
        for cost, values in choices:
            if spent + cost + suffix[index + 1] > bound:
                break
            delta = 0
            for site, value in zip(sites, values):
                word[site] = value
                delta += powers[site] * value
            yield from visit(index + 1, spent + cost, evaluation + delta)

    return visit(0, 0, 0)


def verify_readings(word, profiles, local_keys, prime, native_tag, real_basis, omega):
    n = len(word)
    m = n // 2
    tagged = [a + native_tag * b for a, b in zip(word, rotate(word, m))]
    split = np.array(tagged, dtype='int64') @ real_coordinate_matrix(n)
    real_b = physical_real(list(map(int, split[m:])))
    assert evaluate(real_b, omega, prime) == 0
    first_digit = tagged[1] + tagged[n - 1]
    readings = []
    for ell, key in zip((3, 5), local_keys):
        mask, coefficients, raw_first = profiles[ell][key][0]
        sites = [j for j in range(m) if mask >> j & 1]
        denominator = [sum(c * real_basis[j][i] for j, c in zip(sites, coefficients))
                       for i in range(n)]
        t = (raw_first - first_digit) * pow(prime, -1, ell) % ell
        ring = fmpz_mod_poly_ctx(ell)
        mod_poly = ring([1] + [0] * (n - 1) + [1])
        assert evaluate(denominator, omega, prime) == 0
        assert ((ring(real_b) + prime * t) * ring(denominator)) % mod_poly == ring([prime])
        readings.append({'ell': ell, 'rows_one_based': [j + 1 for j in sites],
                         'coefficients': coefficients, 'scalar_mod_ell': t})
    return readings


def independent_common_support_control(native, real_basis, bound, tag, prime):
    """Find all native minima independently, then test every local scalar on each."""
    n = len(native)
    m = n // 2
    split = real_coordinate_matrix(n)
    solutions, nodes = shortest_coefficients(gram_matrix(native), bound)
    parameters = []
    for ell in (3, 5):
        ring = fmpz_mod_poly_ctx(ell)
        mod_poly = ring([1] + [0] * (n - 1) + [1])
        row_inverse = nmod_mat([[x % ell for x in row[:m]] for row in real_basis], ell).inv()
        parameters.append((ell, ring, mod_poly, row_inverse))
    minimum_union = m + 1
    for coefficients in solutions:
        word = combination(coefficients, native)
        tagged = [x + tag * y for x, y in zip(word, rotate(word, m))]
        digits = np.array(tagged, dtype='int64') @ split
        real_b = physical_real(list(map(int, digits[m:])))
        supports = []
        for ell, ring, mod_poly, row_inverse in parameters:
            options = []
            for t in range(ell):
                shifted = ring(real_b) + prime * t
                if shifted.gcd(mod_poly).degree() != 0:
                    continue
                denominator = prime * shifted.inverse_mod(mod_poly) % mod_poly
                coords = nmod_mat([[int(denominator[j]) for j in range(m)]], ell) * row_inverse
                options.append(sum(1 << j for j, c in enumerate(coords.tolist()[0]) if c))
            supports.append(options)
        for left, right in product(*supports):
            minimum_union = min(minimum_union, (left | right).bit_count())
    return {'native_minima': len(solutions), 'sphere_nodes': nodes,
            'smallest_common_row_set': minimum_union}


def replay():
    n, prime, omega = 16, 198241, 88701
    tag, max_support, modulus = 4, 3, 15
    i_at_omega = pow(omega, n // 2, prime)
    native_tag = tag + modulus * (
        (pow(i_at_omega, -1, prime) - tag) * pow(modulus, -1, prime) % prime
    )
    assert native_tag * i_at_omega % prime == 1 and native_tag % modulus == tag
    native = reduce_rows(native_basis(n, prime, omega), .99)
    incumbent = min(map(energy, native))
    bound = incumbent - 1
    real_basis = real_prime_basis(n, prime, omega)
    profiles, local_work = {}, {}
    for ell in (3, 5):
        profiles[ell], local_work[ell] = local_inventory(real_basis, prime, ell, max_support)
    tables, block_assignments = block_tables(n, tag, modulus, bound)
    keys5 = list(profiles[5])
    array5 = np.array(keys5, dtype=np.int32)
    work = Counter()
    best = incumbent
    first = None
    common_hits = 0
    for key3, records3 in profiles[3].items():
        combined = (10 * np.array(key3, dtype=np.int32) + 6 * array5) % modulus
        minimum_cost = np.zeros(len(array5), dtype=np.int32)
        block_keys = []
        for _, columns, _, minimum in tables:
            keys = sum(combined[:, col] * modulus**d for d, col in enumerate(columns))
            block_keys.append(keys)
            minimum_cost += minimum[keys]
        for index in np.flatnonzero(minimum_cost <= bound):
            work['affordable_profiles'] += 1
            key5 = keys5[index]
            common = any((a[0] | b[0]).bit_count() <= max_support
                         for a, b in product(records3, profiles[5][key5]))
            if common:
                work['common_profiles'] += 1
            options = [(table[0], table[2][int(keys[index])])
                       for table, keys in zip(tables, block_keys)]
            for word in assemble(options, bound, n, prime, omega, work, common):
                work['native_hits'] += 1
                common_hits += int(common)
                if energy(word) < best:
                    best = energy(word)
                    readings = verify_readings(word, profiles, (key3, key5), prime,
                                                native_tag, real_basis, omega)
                    first = {'energy': best, 'witness': word, 'readings': readings}
    assert first and best == 8 and common_hits == 0
    smaller, lower_nodes, stopped = sphere(native, best - 1, None)
    assert smaller is None and not stopped
    control = independent_common_support_control(native, real_basis, bound, tag, prime)
    assert control['smallest_common_row_set'] > max_support
    return {
        'input': [n, prime, omega], 'local_tag': tag, 'native_tag': native_tag,
        'lll_incumbent': incumbent, 'native_bound': bound, 'local_inventories': local_work,
        'crt_pairs': len(profiles[3]) * len(profiles[5]), 'block_assignments': block_assignments,
        'cost': dict(work), 'common_hits': common_hits, 'strict_improvement': first,
        'certified_minimum': best, 'lower_sphere_nodes': lower_nodes,
        'independent_common_support_control': control,
    }


if __name__ == '__main__':
    print(json.dumps(replay(), indent=2))
