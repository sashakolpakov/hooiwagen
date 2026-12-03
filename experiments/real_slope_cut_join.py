"""Join translated real slopes by sorting exact native evaluations after coordinate cuts.

Run with python-flint and NumPy. The degree-16 fixture and source cap were selected
after exploratory trials. The search computes its sources, shifts and energy bound
from the stated input. The final native sphere audit runs after the join.
"""

import json
from collections import Counter

import numpy as np
from flint import fmpz_mat, fmpz_mod_poly_ctx

from real_affine_source_selector import (
    energy, enumerate_sources, evaluate, native_basis, price_source,
    real_prime_basis, reduce_rows, rotate, sphere,
)
from relative_norm_unit_orbit import signed_rotations


def physical_real(coefficients):
    """Convert real-basis digits to the physical coefficient basis."""
    return list(coefficients) + [0] + [-z for z in coefficients[:0:-1]]


def physical_real_batch(real_rows):
    return np.column_stack((
        real_rows, np.zeros(len(real_rows), dtype='int64'), -real_rows[:, :0:-1],
    ))


def real_coordinate_matrix(n):
    """Right multiplication splits a physical row into the real digits of a+Xb."""
    m = n // 2
    basis = [physical_real([int(i == j) for i in range(m)]) for j in range(m)]
    matrix = fmpz_mat(basis + [rotate(row, 1) for row in basis])
    inverse = matrix.inv().tolist()
    assert all(value.denominator == 1 for row in inverse for value in row)
    return np.array([[int(value) for value in row] for row in inverse], dtype='int64')


def multiplication_matrix(word):
    return np.array([rotate(word, j) for j in range(len(word))], dtype='int64')


def native_shifts(native, prime, incumbent):
    n = len(native[0])
    provenance = {}
    for index, row in enumerate(native, start=1):
        if energy(row) <= incumbent + 1:
            for exponent, shift in enumerate(signed_rotations(row)):
                provenance.setdefault(shift, {'basis_row': index, 'root_exponent': exponent})
    zero = (0,) * n
    prime_x = (0, prime) + (0,) * (n - 2)
    shifts = [zero, prime_x] + sorted(provenance, key=lambda s: (energy(s), s))
    provenance[zero] = {'constant': 'zero'}
    provenance[prime_x] = {'constant': 'pX'}
    return shifts, provenance


def equal_key_indices(left, right):
    """Report the full Cartesian product within each matching key bucket."""
    order = np.argsort(right)
    sorted_right = right[order]
    lower = np.searchsorted(sorted_right, left, side='left')
    upper = np.searchsorted(sorted_right, left, side='right')
    sizes = upper - lower
    left_indices = np.repeat(np.arange(len(left)), sizes)
    starts = np.cumsum(sizes) - sizes
    offsets = np.arange(len(left_indices)) - starts[left_indices]
    return left_indices, order[lower[left_indices] + offsets]


def source_control(sources, real, prime, omega, modulus, bound):
    residuals = [[modulus * x for x in row] for row in real]
    controls = Counter()
    for _, word in sources:
        hit, work = price_source(word, residuals, prime, omega, modulus, bound)
        assert hit is None
        for name in ('pure_fiber_nodes', 'projection_nodes', 'mixed_fiber_nodes',
                     'nonzero_residuals_up_to_sign'):
            controls[name] += work[name]
    return dict(controls)


def replay():
    n, prime, omega = 16, 99713, 43978
    modulus, source_cap = 8, 74
    m = n // 2
    ring = fmpz_mod_poly_ctx(modulus)
    cyclotomic = ring([1] + [0] * (n - 1) + [1])
    root = ring([0, 1])
    native = reduce_rows(native_basis(n, prime, omega), .99)
    incumbent = min(map(energy, native))
    bound = incumbent - 1
    real = real_prime_basis(n, prime, omega)
    sources, source_nodes = enumerate_sources(real, prime, omega, source_cap)
    controls = source_control(sources, real, prime, omega, modulus, bound)
    shifts, provenance = native_shifts(native, prime, incumbent)

    # When both shifts coincide their unique possible residue is minus that shift.
    assert modulus**2 > 4 * bound
    for shift in shifts:
        centered = tuple((-z + modulus // 2) % modulus - modulus // 2 for z in shift)
        assert evaluate(centered, omega, prime) or not (0 < energy(centered) <= bound)

    split = real_coordinate_matrix(n)
    shift_coords = np.array(shifts, dtype='int64') @ split
    shift_a = physical_real_batch(shift_coords[:, :m])
    shift_b = physical_real_batch(shift_coords[:, m:])
    slope_polys, residuals = [], []
    for _, source in sources:
        slope = list(source)
        slope[1] -= 1
        slope_polys.append(ring(slope))
        residuals.append((shift_b @ multiplication_matrix(slope) - shift_a) % modulus)

    eval_weights = np.array([pow(omega, j, prime) for j in range(n)], dtype='int64')
    inverses = {}
    work = Counter()
    improvements = []
    best = incumbent
    for j, slope_j in enumerate(slope_polys):
        for i in range(j):
            work['source_pairs'] += 1
            slope_i = slope_polys[i]
            delta = slope_j - slope_i
            # At the dyadic residue field, nonconstant real basis digits cancel in pairs.
            if int(delta[0]) % 2 == 0:
                work['nontransverse_pairs'] += 1
                continue
            work['transverse_pairs'] += 1
            key = tuple(map(int, delta.coeffs()))
            if key not in inverses:
                inverse = ring([1])
                for _ in range((modulus * n).bit_length() - 1):
                    inverse = (inverse * inverse * delta) % cyclotomic
                assert (inverse * delta) % cyclotomic == ring([1])
                inverses[key] = inverse

            # If e_i=u_i*b(s_i)-a(s_i), f = ((u_j+X)e_i-(u_i+X)e_j)/(u_j-u_i).
            left_factor = (slope_j + root) * inverses[key] % cyclotomic
            right_factor = (slope_i + root) * inverses[key] % cyclotomic
            left = residuals[i] @ multiplication_matrix([int(left_factor[k]) for k in range(n)]) % modulus
            right = residuals[j] @ multiplication_matrix([int(right_factor[k]) for k in range(n)]) % modulus
            work['list_elements_formed'] += len(left) + len(right)
            for cut in range(modulus):
                work['cuts'] += 1
                left_lift = left + modulus * (left < cut)
                right_lift = right + modulus * (right < cut)
                left_keys = (left_lift @ eval_weights) % prime
                right_keys = (right_lift @ eval_weights) % prime
                work['keys_computed'] += len(left_keys) + len(right_keys)
                left_idx, right_idx = equal_key_indices(left_keys, right_keys)
                work['equal_keys'] += len(left_idx)
                different = left_idx != right_idx
                work['diagonal_skipped'] += int(np.count_nonzero(~different))
                left_idx, right_idx = left_idx[different], right_idx[different]
                candidates = left_lift[left_idx] - right_lift[right_idx]
                energies = np.einsum('ij,ij->i', candidates, candidates)
                work['collider_norm_checks'] += len(energies)

                for index in np.flatnonzero((energies > 0) & (energies <= bound)):
                    cost = int(energies[index])
                    word = tuple(map(int, candidates[index]))
                    assert cost == energy(word) and evaluate(word, omega, prime) == 0
                    work['verified_nonzero_affordable'] += 1
                    if cost >= best:
                        continue
                    best = cost
                    readings = []
                    for source_index, shift_index in ((i, int(left_idx[index])),
                                                      (j, int(right_idx[index]))):
                        shift = shifts[shift_index]
                        translated = np.array(word) + shift
                        digits = translated @ split
                        a = ring(physical_real(list(map(int, digits[:m]))))
                        b = ring(physical_real(list(map(int, digits[m:]))))
                        assert (a - slope_polys[source_index] * b) % cyclotomic == 0
                        source_energy, source = sources[source_index]
                        readings.append({
                            'source_rank': source_index + 1, 'source_energy': source_energy,
                            'source': source, 'shift_index': shift_index, 'shift': shift,
                            'shift_provenance': provenance[shift], 'shift_energy': energy(shift),
                            'translated_energy': int(energy(translated)),
                            'denominator_unit': bool(int(b[0]) % 2),
                        })
                    improvements.append({
                        'energy': cost, 'witness': word, 'cut': cut, 'readings': readings,
                        'keys_through_cut': work['keys_computed'],
                        'collider_checks_through_cut': work['collider_norm_checks'],
                    })

    work['distinct_differences_inverted'] = len(inverses)
    smaller, nodes, stopped = sphere(native, best - 1, None)
    assert smaller is None and not stopped and best == 8
    return {
        'input': [n, prime, omega], 'modulus': modulus, 'source_cap': source_cap,
        'sources': len(sources), 'source_nodes': source_nodes, 'shifts': len(shifts),
        'lll_incumbent': incumbent, 'search_bound': bound, 'direct_controls': controls,
        'cost': dict(work), 'improvements': improvements, 'certified_minimum': best,
        'lower_sphere_nodes': nodes,
    }


if __name__ == '__main__':
    print(json.dumps(replay(), indent=2))
