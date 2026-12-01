"""All ring-unit coordinate lines miss the certified H19 minimum orbit.

Exact replay, independent of LLL and of PARI. The complete base minimum
set is an existing research certificate, not input to a proposed solver.
"""
from fractions import Fraction as F
from math import gcd, lcm
from pathlib import Path
import hashlib
import json

from exact_svp import energy
from scalar_schur import (
    add, congruence, identity, inverse, matmul, matrix_vector, power, scale,
)
from semilinear_descent import rational_multiplication, rank_mod_prime
from sunit_probe import determinant


def main():
    directory = Path(__file__).parent
    source_names = ('nonfree_class_data', 'nonfree_class', 'nonfree_minima',
                    'profile_cover_probe', 'unit_line_obstruction_data')
    sources = {name: directory/(name+'.json') for name in source_names}
    base, known, minima, profiles, data = [json.loads(path.read_text()) for path in sources.values()]
    g, j = tuple(map(tuple, known['gram'])), tuple(map(tuple, known['action']))
    assert known['minimum'] == 3 and known['kernel_minimum'] == 4
    basis = scale(F(1, 193), tuple(map(tuple, base['coefficient_basis_numerator'])))
    basis_inverse = inverse(basis)
    sigma = tuple(tuple((-1)**i*int(i == k) for k in range(32)) for i in range(32))
    h = g
    for exponent, sign in ((4, 1), (8, -1), (10, 1), (12, 1)):
        filt = add(identity(32), scale(sign, power(j, exponent)))
        assert determinant(filt) != 0
        h = add(h, congruence(g, filt))
    profile = next(r for r in profiles['records'] if r['profile_index'] == 5)
    assert h == tuple(map(tuple, profile['metric']))
    points = list(map(tuple, minima['all_minima']))
    assert len(points) == 1024 and all(energy(g, v) == 3 for v in points)
    values = [energy(h, v) for v in points]
    assert min(values) == 19
    target = {v for v, q in zip(points, values) if q == 19}
    assert len(target) == 64 and target == set(map(tuple, profile['target_points']))
    # Non-base-minimum C points have q>=5, and all four filters land
    # injectively in K: H>=5+4*4=21. On K\{0}, H>=5*4=20.
    v0 = tuple(profile['target_points'][0])
    orbit, current = set(), v0
    for _ in range(64):
        orbit.add(current)
        current = tuple(matrix_vector(j, current))
    assert orbit == target

    v = matrix_vector(basis, v0)
    sigma_v = tuple((-1)**i*x for i, x in enumerate(v))
    ratio = matrix_vector(inverse(rational_multiplication(sigma_v)), v)
    ratio_denominator = lcm(*(x.denominator for x in ratio))
    assert ratio_denominator == 5983 == 31*193
    assert ratio[0] == F(167, 5983) and gcd(167, 5983) == 1
    # sigma(zeta^k v)=(-1)^k zeta^k sigma(v), so the orbit ratios
    # alternate between ratio and -ratio, all nonintegral.
    tau = matmul(basis_inverse, matmul(rational_multiplication(ratio), matmul(sigma, basis)))
    assert matmul(tau, tau) == identity(32)
    assert matmul(tau, j) == scale(-1, matmul(j, tau))
    assert congruence(h, tau) == h
    assert matrix_vector(tau, v0) == v0
    denominator = lcm(*(x.denominator for row in tau for x in row))
    assert denominator == 31
    numerator = tuple(tuple(int(denominator*x) for x in row) for row in tau)
    assert rank_mod_prime(numerator, 31) == 2
    plus, minus = tuple(map(tuple, data['plus_basis'])), tuple(map(tuple, data['minus_basis']))
    assert matmul(tau, plus) == plus and matmul(tau, minus) == scale(-1, minus)
    combined = tuple(a+b for a, b in zip(plus, minus))
    assert abs(determinant(combined)) == 31**2
    coordinates = matrix_vector(inverse(combined), v0)
    assert all(x.denominator == 1 for x in coordinates)
    assert all(x == 0 for x in coordinates[16:])

    x = tuple(-int(i == 0)+int(i == 2)-int(i == 8) for i in range(32))
    x_coordinates = matrix_vector(basis_inverse, x)
    assert x_coordinates == (-1,)+(0,)*31
    assert (-1+151-pow(151, 4, 193)) % 193 == 0
    f31 = add(identity(32), add(j, power(j, 3)))
    h31 = add(scale(8, g), congruence(g, f31))
    assert [energy(metric, x_coordinates) for metric in (g, h31, h)] == [3, 31, 25]
    result = {
        'all_exact_checks_passed': True,
        'metric_minimum': 19, 'kernel_minimum_lower_bound': 20,
        'nonbase_coset_minimum_lower_bound': 21,
        'complete_minimum_count': 64, 'minimum_set_is_one_full_J_orbit': True,
        'field_ratio_denominator': ratio_denominator,
        'field_ratio_numerator': [int(ratio_denominator*x) for x in ratio],
        'nonintegral_constant_coefficient': '167/5983',
        'all_ring_unit_preconditioned_coordinate_lines_miss_every_minimum': True,
        'scope': 'Fixed field/ideal identification and lines u Kprime, u in R units; not arbitrary lower-field lines or LLL bases',
        'rational_tau_denominator': 31, 'rational_tau_overlap_index': 31**2,
        'rational_tau_is_H19_isometry_and_fixes_minimum': True,
        'rational_tau_eigenmodule_ranks': [16, 16],
        'input_known_sigma_pilot_energies_base_H31_H19': [3, 31, 25],
        'involution_selector_implemented': False, 'quasipolynomial_exact_svp_proved': False,
        'source_sha256': {k: hashlib.sha256(path.read_bytes()).hexdigest() for k, path in sources.items()},
    }
    Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: result[k] for k in ('all_exact_checks_passed', 'metric_minimum',
        'complete_minimum_count', 'nonintegral_constant_coefficient',
        'rational_tau_overlap_index', 'quasipolynomial_exact_svp_proved')}))


if __name__ == '__main__':
    main()
