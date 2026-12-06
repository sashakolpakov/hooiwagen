"""Exact certificates for commensurable lower-field descent.

No PARI, class-group oracle, floating point, or shortest-vector search is
used in replay. Existing complete minimum/class-order certificates are
referenced explicitly. The supplied minimum vector is verification data,
not a solution of the open involution-selection problem.
"""
from fractions import Fraction as F
from math import gcd, lcm
from pathlib import Path
import hashlib
import json

from nonfree_class import evaluate_mod, hensel_root
from scalar_schur import (
    congruence, identity, inverse, matmul, matrix_vector, scale, shift_matrix,
)
from sunit_probe import determinant, multiplication_matrix
from exact_svp import energy


def rational_multiplication(v):
    denominator = lcm(*(x.denominator for x in v))
    return scale(F(1, denominator),
                 multiplication_matrix(tuple(int(denominator*x) for x in v)))


def rank_mod_prime(matrix, p):
    rows = [[x % p for x in row] for row in matrix]
    rank = 0
    for c in range(len(rows[0])):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][c]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inverse_pivot = pow(rows[rank][c], -1, p)
        rows[rank] = [(inverse_pivot*x) % p for x in rows[rank]]
        for i in range(len(rows)):
            if i != rank:
                factor = rows[i][c]
                rows[i] = [(x-factor*y) % p for x, y in zip(rows[i], rows[rank])]
        rank += 1
    return rank


def main():
    directory = Path(__file__).parent
    sources = {name: directory/(name+'.json') for name in
               ('nonfree_class_data', 'nonfree_class', 'nonfree_search', 'semilinear_descent_data')}
    base, known, recovered, data = [json.loads(sources[name].read_text()) for name in sources]
    n, p, a, abar = 32, 193, 94, 154
    assert known['ordinary_class_order_from_principality_square_argument'] == 17
    assert known['minimum'] == 3 and known['kernel_minimum'] == 4
    lower_numerator = data['lower_generator_numerator']
    assert len(lower_numerator) == n//2 and data['lower_generator_denominator'] == p
    numerator = tuple(lower_numerator[i//2] if i % 2 == 0 else 0 for i in range(n))
    roots = [r for r in range(1, p) if pow(r, n, p) == p-1]
    assert len(roots) == n and a*abar % p == 1
    assert all(evaluate_mod(numerator, r, p) == 0 for r in roots
               if r not in (abar, (-abar) % p))
    for r in (a, (-a) % p):
        lifted, modulus = hensel_root(n, p, r, 2)
        assert evaluate_mod(numerator, lifted, modulus) == 0
    assert determinant(multiplication_matrix(numerator)) == p**n
    # Equal-index containment proves (numerator/p)R = I sigma(I).

    basis = scale(F(1, base['basis_denominator']),
                  tuple(map(tuple, base['coefficient_basis_numerator'])))
    gram = congruence(identity(n), basis)
    action = matmul(inverse(basis), matmul(shift_matrix(n), basis))
    assert gram == tuple(map(tuple, known['gram']))
    v = tuple(F(x, recovered['vector_denominator']) for x in recovered['vector_numerator'])
    sigma_v = tuple((-1)**i*x for i, x in enumerate(v))
    u = matrix_vector(inverse(rational_multiplication(sigma_v)), v)
    sigma = tuple(tuple((-1)**i*int(i == j) for j in range(n)) for i in range(n))
    tau = matmul(inverse(basis), matmul(rational_multiplication(u), matmul(sigma, basis)))
    assert matmul(tau, tau) == identity(n)
    assert matmul(tau, action) == scale(-1, matmul(action, tau))
    assert congruence(gram, tau) == gram
    v_coordinates = matrix_vector(inverse(basis), v)
    assert all(x.denominator == 1 for x in v_coordinates)
    assert matrix_vector(tau, v_coordinates) == v_coordinates
    assert energy(gram, v_coordinates) == 3

    denominator = lcm(*(x.denominator for row in tau for x in row))
    assert denominator == 31
    tau_numerator = tuple(tuple(int(denominator*x) for x in row) for row in tau)
    rank = rank_mod_prime(tau_numerator, 31)
    assert rank == 4
    # J0={x in Z^n : tau(x) in Z^n}; its index is 31^rank.
    plus, minus = tuple(map(tuple, data['plus_basis'])), tuple(map(tuple, data['minus_basis']))
    assert len(plus) == len(minus) == n
    assert all(len(row) == n//2 for row in plus+minus)
    assert matmul(tau, plus) == plus
    assert matmul(tau, minus) == scale(-1, minus)
    combined = tuple(x+y for x, y in zip(plus, minus))
    assert abs(determinant(combined)) == 31**rank
    # Its columns lie in J0 with the same index: exact equality follows.
    coordinates = matrix_vector(inverse(combined), v_coordinates)
    assert all(x.denominator == 1 for x in coordinates)
    assert all(x == 0 for x in coordinates[n//2:])
    lower_action = matmul(inverse(combined), matmul(action, combined))
    assert all(x.denominator == 1 for row in lower_action for x in row)
    assert all(lower_action[i][j] == 0 for i in range(n//2) for j in range(n//2))
    assert all(lower_action[i][j] == 0 for i in range(n//2, n) for j in range(n//2, n))
    assert all(x == 0 for row in matmul(tuple(zip(*plus)), matmul(gram, minus)) for x in row)

    result = {'all_exact_checks_passed': True,
              'I_times_sigmaI_principal_verified_without_class_group_oracle': True,
              'ordinary_class_order_17_reference': 'nonfree_class.json',
              'lattice_preserving_sigma_semilinear_map_excluded': True,
              'tau_is_involution': True, 'tau_is_isometry': True,
              'tau_anticommutes_with_J': True, 'tau_denominator': denominator,
              'rank_tau_numerator_mod31': rank, 'overlap_index': 31**rank,
              'plus_and_minus_ordinary_ranks': [16, 16],
              'exact_eigenmodule_sum_equals_overlap': True,
              'each_eigenmodule_minimum_from_base_certificate': 3,
              'shortest_vector_supplied_only_for_verification': True,
              'computable_quasipolynomial_involution_family_proved': False,
              'quasipolynomial_exact_svp_proved': False,
              'source_sha256': {k: hashlib.sha256(v.read_bytes()).hexdigest() for k, v in sources.items()}}
    Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: result[k] for k in ('all_exact_checks_passed', 'tau_denominator',
                                           'overlap_index', 'exact_eigenmodule_sum_equals_overlap',
                                           'quasipolynomial_exact_svp_proved')}))


if __name__ == '__main__':
    main()
