"""A certified metric stress instance, not an assumed short-vector oracle.

The base module's complete minimum-three set and kernel minimum four
were verified separately. This script uses those research certificates
to verify a new input of minimum31 and kernel minimum at least36.
The actual proposal receives only G,J,delta,n,B.
"""
from pathlib import Path
import hashlib
import json

from binary_kernel_proposal import audit
from exact_svp import energy
from scalar_schur import add, congruence, identity, matrix_vector, power, scale
from sunit_probe import determinant


def main():
    directory = Path(__file__).parent
    base_source = directory/'nonfree_class.json'
    minima_source = directory/'nonfree_minima.json'
    p = json.loads(base_source.read_text())
    g, j = tuple(map(tuple, p['gram'])), tuple(map(tuple, p['action']))
    points = json.loads(minima_source.read_text())['all_minima']
    assert len(points) == 1024
    assert p['minimum'] == 3 and p['kernel_minimum'] == 4
    f = add(identity(32), add(j, power(j, 3)))
    assert determinant(f) != 0
    values = [energy(g, matrix_vector(f, v)) for v in points]
    assert all(energy(g, v) == 3 for v in points)
    assert min(values) == 7
    h = add(scale(8, g), congruence(g, f))
    assert min(energy(h, v) for v in points) == 31
    # F maps K into K and is injective: H(y)>=8*4+4=36 on K\{0}.
    # F=1 mod Pi; on C, every non-base-minimum has H>=8*5+3=43.
    record = audit(h, j, (1,)+(0,)*31, 32, 31)
    record['construction'] = {
        'base_minimum': 3, 'base_kernel_minimum': 4,
        'coefficient_t': 8, 'filter': '1+X+X^3',
        'filter_minimum_on_complete_base_minimizers': 7,
        'new_minimizer_count': values.count(7),
        'verified_primitive_minimum': 31,
        'certified_kernel_lower_bound': 36,
        'non_base_minimum_coset_energy_lower_bound': 43,
        'base_sha256': hashlib.sha256(base_source.read_bytes()).hexdigest(),
        'complete_minima_sha256': hashlib.sha256(minima_source.read_bytes()).hexdigest(),
        'certificate_scope': 'Relies on previously verified complete base minimum set and kernel minimum',
    }
    record['basis_reduction'] = 'Deterministic exact Gram-LLL: delta=3/4, half upwards, descending size reductions'
    record['uniform_success_bound_proved'] = False
    Path(__file__).with_suffix('.json').write_text(json.dumps(record, default=str, indent=2)+'\n')
    print(json.dumps({'success_lower_bound': str(record['verified_mixture_success_lower_bound']),
                      'audited_bases': record['audited_basis_prefix'],
                      'basis_checks': [{'s': b['basis_index'], 'p': str(b['verified_good_mass']),
                                        'minimum_found': str(b['minimum_found']),
                                        'complete': b['tree_complete']}
                                       for b in record['basis_audits']]}), flush=True)


if __name__ == '__main__':
    main()
