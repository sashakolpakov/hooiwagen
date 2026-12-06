"""Exact replay for the fixed-Gram degree-two odd-product obstruction.

Uses the separately checked characteristic minimum16 of the base module.
No SDP is needed: the cap holds for arbitrary odd products and weights.
Small full Sym^2 identities verify the normalization, while the genuine
32-dimensional cap uses traces, without forming a 528x528 SDP.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from pathlib import Path
import hashlib
import importlib.util
import json

from exact_svp import energy, ldl, transpose
from scalar_schur import add, congruence, identity, inverse, matmul, matrix_vector, scale
from sunit_probe import determinant


def symmetric_square_gram(g):
    pairs = list(combinations_with_replacement(range(len(g)), 2))
    tensors = [[(i, j)] if i == j else [(i, j), (j, i)] for i, j in pairs]
    return tuple(tuple(sum(g[a][c]*g[b][d] for a, b in u for c, d in v)
                       for v in tensors) for u in tensors)


def product_coefficients(x, y):
    return tuple(x[i]*y[j] if i == j else x[i]*y[j]+x[j]*y[i]
                 for i, j in combinations_with_replacement(range(len(x)), 2))


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def inner(g, x, y):
    return sum(a*b for a, b in zip(x, matrix_vector(g, y)))


def block_diagonal(a, copies):
    n = len(a)
    return tuple(tuple(a[i % n][j % n] if i//n == j//n else 0
                       for j in range(n*copies)) for i in range(n*copies))


def full_upper_action(j, copies):
    n, d = len(j), len(j)*copies
    result = [[0]*d for _ in range(d)]
    for b in range(1, copies):
        for i in range(n):
            result[b*n+i][(b-1)*n+i] = 1
    for i in range(n):
        for k in range(n):
            result[i][(copies-1)*n+k] = j[i][k]
    return tuple(map(tuple, result))


def main():
    # Complete small matrix checks of both Sym^2 identities.
    test_g = ((3, 1, 0), (1, 2, 1), (0, 1, 3))
    test_m = ((5, 1, 0), (1, 4, 1), (0, 1, 6))
    x, y = (1, 2, -1), (2, -1, 1)
    gi = inverse(test_g)
    hg, hm = symmetric_square_gram(test_g), symmetric_square_gram(test_m)
    hgi = inverse(hg)
    coefficients = product_coefficients(x, y)
    lhs = energy(hgi, coefficients)
    rhs = (energy(gi, x)*energy(gi, y)+inner(gi, x, y)**2)/2
    assert lhs == rhs
    a = matmul(gi, test_m)
    assert trace(matmul(hgi, hm)) == (trace(a)**2+trace(matmul(a, a)))/2

    directory = Path(__file__).parent
    base_path = directory/'nonfree_class.json'
    obstruction_path = directory/'odd_dual_obstruction.json'
    base = json.loads(base_path.read_text())
    obstruction = json.loads(obstruction_path.read_text())
    g, j = tuple(map(tuple, base['gram'])), tuple(map(tuple, base['action']))
    assert base['minimum'] == 3 and base['kernel_minimum'] == 4
    assert obstruction['all_exact_checks_passed'] and obstruction['characteristic_minimum'] == 16
    assert obstruction['input_sha256'] == hashlib.sha256(base_path.read_bytes()).hexdigest()
    assert determinant(g) == 1
    raw_inverse = inverse(g)
    assert all(z.denominator == 1 for row in raw_inverse for z in row)
    ginv = tuple(tuple(int(z) for z in row) for row in raw_inverse)
    characteristic = tuple(obstruction['characteristic_norm_sixteen_witness'])
    ell = matrix_vector(g, characteristic)
    assert energy(g, characteristic) == energy(ginv, ell) == 16
    c = tuple(g[i][i] % 2 for i in range(32))
    assert all((a-b) % 2 == 0 for a, b in zip(ell, c))

    # The independently found base pair proves maximal affine grid two.
    v = tuple(base['norm_three_witness'])
    for _ in range(10):
        v = matrix_vector(j, v)
    w = tuple(base['kernel_norm_four_witness'])
    assert energy(g, v) == 3 and energy(g, w) == 4 and inner(g, v, w) == 1
    records = []
    for copies in (1, 2, 4):
        d = 32*copies
        gd, jd = block_diagonal(g, copies), full_upper_action(j, copies)
        gdi = block_diagonal(ginv, copies)
        # Build the inverse companion directly, since its block direction differs.
        jdi = tuple(tuple(jd[k][i] for k in range(d)) for i in range(d))
        jdi = matmul(gdi, matmul(jdi, gd))
        assert matmul(jd, jdi) == identity(d)
        a = add(scale(18, identity(d)), scale(-1, add(jd, jdi)))
        metric = matmul(gd, a)
        assert metric == transpose(metric)
        assert congruence(metric, jd) == metric
        ldl(metric)
        tr_a = trace(a)
        tr_square = sum(a[i][k]*a[k][i] for i in range(d) for k in range(d))
        assert tr_a == 18*d and tr_square == 326*d
        sym_trace = (tr_a*tr_a+tr_square)//2
        odd_minimum = 16*copies
        bound_squared = F(2*sym_trace, odd_minimum*odd_minimum)
        if copies == 1:
            assert sym_trace == 171104 and bound_squared == F(5347, 4)
            assert 36**2 < bound_squared < 37**2
        assert bound_squared < 38**2 < 52**2
        ell_d = ell*copies
        assert energy(gdi, ell_d) == odd_minimum
        v_d = v+(0,)*(d-32)
        assert energy(metric, v_d) == 54
        neighbor = matrix_vector(jd, v_d)
        if copies >= 4:
            assert inner(metric, v_d, neighbor) == -3
            one_block_five = tuple(a-b for a, b in zip(v, w))+(0,)*(d-32)
            mixed = v+w+(0,)*(d-64)
            assert energy(metric, one_block_five) == 90
            assert energy(metric, mixed) == 124
        records.append({'scalar_extension_copies': copies, 'dimension': d,
                        'full_upper_action_used': True, 'trace_A': tr_a,
                        'trace_A_squared': tr_square, 'trace_Sym2_A': sym_trace,
                        'odd_dual_minimum': odd_minimum,
                        'degree2_certificate_weight_cap': str(bound_squared),
                        'raw_q_cap_strictly_less_than': 37 if copies == 1 else 38,
                        'primitive_minimum_lower_from_base_bounds': 52 if copies == 1 else 54,
                        'primitive_upper_witness_energy': 54, 'kernel_lower_bound': 68,
                        'adjacent_minimum_orbit_inner_product': -3 if copies >= 4 else None,
                        'affine_grid_energy_witnesses': [54, 90, 124] if copies >= 4 else None})

    solvers = []
    if importlib.util.find_spec('cvxpy') is not None:
        import cvxpy
        solvers = cvxpy.installed_solvers()
    report = {'all_exact_checks_passed': True,
              'small_Sym2_inverse_norm_identity_checked': True,
              'small_Sym2_trace_identity_checked': True,
              'base_input_sha256': hashlib.sha256(base_path.read_bytes()).hexdigest(),
              'characteristic_obstruction_sha256': hashlib.sha256(obstruction_path.read_bytes()).hexdigest(),
              'characteristic_lower_bound_dependency': 'Previously verified complete norm<=8 exclusion and modulo8 argument',
              'degree2_obstruction_all_odd_covector_products': True,
              'degree2_obstruction_arbitrary_nonnegative_weights': True,
              'records': records, 'available_cvxpy_solvers': solvers,
              'SDP_job_run': False, 'large_Sym2_matrix_constructed': False,
              'Gram_freedom_or_full_SOS_refuted': False,
              'quasipolynomial_exact_svp_refuted': False}
    Path(__file__).with_suffix('.json').write_text(json.dumps(report, default=str, indent=2)+'\n')
    print(json.dumps({'all_exact_checks_passed': True,
                      'dimensions': [r['dimension'] for r in records],
                      'base_degree2_weight_cap': str(F(5347, 4)),
                      'available_cvxpy_solvers': solvers, 'SDP_needed': False}), flush=True)


if __name__ == '__main__':
    main()
