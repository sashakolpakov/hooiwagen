"""Binary-unit proposals with LLL applied to the actual kernel basis.

An exact finite sampler is available for every input. A uniform success
bound on the full target class is unproved. Support audits below are
bounded research checks, not a shortest-vector input to the sampler.
"""
from fractions import Fraction as F
from pathlib import Path
import json

from binary_nearest_plane import audit_support, fixtures
from binary_ramified import evaluate, unit_table
from deterministic_gram_lll import lll_basis
from scalar_schur import add, congruence, identity, inverse, matmul, scale
from sunit_probe import determinant


def kernel_basis(g, j, n, index):
    """Index ranges over 2n; no threshold or short-vector data is used."""
    assert 0 <= index < 2*n
    d = len(g)
    powers = [identity(d)]
    for _ in range(n-1):
        powers.append(matmul(powers[-1], j))
    unit = evaluate(unit_table(n)[index % n][1], powers)
    if index >= n:
        unit = inverse(unit)
    assert all(F(x).denominator == 1 for row in unit for x in row)
    unit = tuple(tuple(int(x) for x in row) for row in unit)
    assert abs(determinant(unit)) == 1
    pi = add(identity(d), scale(-1, j))
    initial = matmul(pi, unit)
    reduction = lll_basis(congruence(g, initial))
    return matmul(initial, reduction)


def audit(g, j, delta, n, bound, basis_budget=None):
    assert len(g) % n == 0 and congruence(g, j) == g
    indices = range(2*n if basis_budget is None else min(2*n, basis_budget))
    good = F(0)
    records = []
    for index in indices:
        basis = kernel_basis(g, j, n, index)
        record = audit_support(g, basis, delta, bound)
        good += record['verified_good_mass']
        records.append({'basis_index': index, 'kernel_basis': basis, **record})
        if good:
            break
    return {'dimension': len(g), 'degree': n, 'ring_rank': len(g)//n,
            'threshold_B': bound, 'full_basis_family_size': 2*n,
            'audited_basis_prefix': len(records), 'basis_audits': records,
            'verified_mixture_success_lower_bound': good/(2*n)}


def main():
    records = []
    for name, g, j, delta, n, bound in fixtures():
        record = {'input': name, **audit(g, j, delta, n, bound)}
        assert record['verified_mixture_success_lower_bound'] > 0
        records.append(record)
        print(json.dumps({'input': name, 'verified_mixture_success_lower_bound':
                          str(record['verified_mixture_success_lower_bound']),
                          'audited_basis_prefix': record['audited_basis_prefix']}), flush=True)
    output = {'all_exact_checks_passed': True, 'records': records,
              'basis_reduction': 'Deterministic exact Gram-LLL: delta=3/4, half upwards, descending size reductions',
              'sampling_uses_only_fair_bits_and_exact_rational_arithmetic': True,
              'uniform_inverse_quasipolynomial_success_proved': False,
              'coherent_circuit_semantics_formalized': False,
              'quasipolynomial_exact_svp_proved': False}
    Path(__file__).with_suffix('.json').write_text(json.dumps(output, default=str, indent=2)+'\n')


if __name__ == '__main__':
    main()
