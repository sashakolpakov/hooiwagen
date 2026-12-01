"""One certified metric per exposed base-minimum correlation profile.

This is a finite falsification of the fixed binary-unit proposal, not
coverage of whole normal cones and not a uniform probability theorem.
The target set is the previously verified complete 1024-point minimum
set of the nonfree degree-32 input. All decisive arithmetic is exact.
"""
from fractions import Fraction as F
from functools import reduce
from math import gcd, lcm
from pathlib import Path
import hashlib
import json
import sys
import time

from binary_nearest_plane import audit_support
from binary_ramified import evaluate, unit_table
from deterministic_gram_lll import lll_basis
from exact_svp import energy, ldl, transpose
from scalar_schur import add, congruence, identity, inverse, matmul, matrix_vector, scale
from sunit_probe import determinant


def profile_groups(g, j, points):
    groups = {}
    for v in points:
        gv, w, profile = matrix_vector(g, v), tuple(v), []
        for _ in range(1, 16):
            w = matrix_vector(j, w)
            profile.append(sum(a*b for a, b in zip(gv, w)))
        groups.setdefault(tuple(profile), []).append(tuple(v))
    return sorted(groups.items())


def exposing_normals(profiles):
    """Floating discovery; exact integer inequalities decide authority."""
    import numpy as np
    from scipy.optimize import linprog
    vectors = np.array(profiles, dtype=int)
    result = []
    nonvertices = []
    for i, s in enumerate(profiles):
        h = tuple(-z for z in s)
        scores = [sum(a*b for a, b in zip(h, t)) for t in profiles]
        if scores[i] >= min(v for k, v in enumerate(scores) if k != i):
            differences = np.array([t-vectors[i] for k, t in enumerate(vectors) if k != i])
            lp = linprog(np.ones(30), A_ub=np.concatenate((-differences, differences), axis=1),
                         b_ub=-np.ones(len(differences)), bounds=(0, None), method='highs')
            if not lp.success:
                pair = next(((a, b) for a in range(len(profiles)) for b in range(a+1, len(profiles))
                             if all(profiles[a][k]+profiles[b][k] == 2*s[k] for k in range(15))), None)
                assert pair is not None, 'No exact nonvertex certificate'
                nonvertices.append({'profile': i, 'midpoint_of': pair})
                continue
            hq = [F(float(a-b)).limit_denominator(10000) for a, b in zip(lp.x[:15], lp.x[15:])]
            den = lcm(*(x.denominator for x in hq))
            hi = [int(x*den) for x in hq]
            divisor = reduce(gcd, (abs(x) for x in hi))
            h = tuple(x//divisor for x in hi)
            scores = [sum(a*b for a, b in zip(h, t)) for t in profiles]
        assert scores[i] < min(v for k, v in enumerate(scores) if k != i)
        result.append((i, h))
    return result, nonvertices


def cell_probability(g, basis, points):
    lower, _ = ldl(congruence(g, basis))
    inverse_twice = scale(2, inverse(basis))
    assert all(F(x).denominator == 1 for row in inverse_twice for x in row)
    inverse_twice = tuple(tuple(int(x) for x in row) for row in inverse_twice)
    good = F(0)
    covered = []
    for index, v in enumerate(points):
        twice_u = matrix_vector(inverse_twice, v)
        ties = 0
        for i in reversed(range(32)):
            twice_r = twice_u[i]+sum(lower[k][i]*twice_u[k] for k in range(i+1, 32))
            if abs(twice_r) > 1:
                break
            ties += abs(twice_r) == 1
        else:
            good += F(1, 2**ties)
            covered.append({'target_index': index, 'ties': ties})
    return good, covered


def main():
    started = time.monotonic()
    directory = Path(__file__).parent
    base_source, point_source = directory/'nonfree_class.json', directory/'nonfree_minima.json'
    base = json.loads(base_source.read_text())
    g, j = tuple(map(tuple, base['gram'])), tuple(map(tuple, base['action']))
    points = list(map(tuple, json.loads(point_source.read_text())['all_minima']))
    assert len(points) == 1024 and base['minimum'] == 3 and base['kernel_minimum'] == 4
    assert all(energy(g, v) == 3 for v in points)
    groups = profile_groups(g, j, points)
    profiles = [s for s, _ in groups]
    assert len(groups) == 16 and all(len(vs) == 64 for _, vs in groups)
    normals, nonvertices = exposing_normals(profiles)
    assert len(normals) == 15 and len(nonvertices) == 1

    powers = [identity(32)]
    for _ in range(31):
        powers.append(matmul(powers[-1], j))
    pi = add(identity(32), scale(-1, j))
    units = [evaluate(u, powers) for _, u in unit_table(32)]
    units += [inverse(u) for u in units]
    initials = [matmul(pi, u) for u in units]
    gj = [matmul(g, p) for p in powers]
    records = []
    found_counterexample = False
    output_path = Path(__file__).with_suffix('.json')
    for profile_index, h in normals:
        weight = sum(abs(z) for z in h)
        min_score = sum(a*b for a, b in zip(h, profiles[profile_index]))
        minimum_r = 6*weight+2*min_score
        t = minimum_r-4*weight+1
        assert weight > 0 and t >= 1
        metric = scale(t+2*weight, g)
        for exponent, coefficient in enumerate(h, 1):
            if coefficient:
                metric = add(metric, scale(coefficient, add(gj[exponent], transpose(gj[exponent]))))
        bound = 3*t+minimum_r
        assert 4*t+4*weight == bound+1
        assert 5*t+4*weight > bound
        assert congruence(metric, j) == metric
        target_points = groups[profile_index][1]
        assert all(energy(metric, v) == bound for v in target_points)
        assert all(energy(metric, v) >= bound+2 for k, (_, vs) in enumerate(groups)
                   if k != profile_index for v in vs)
        ldl(metric)
        cached, basis_records, total_good = {}, [], F(0)
        for index, initial in enumerate(initials):
            if initial in cached:
                p, covered, basis = cached[initial]
            else:
                reduction = lll_basis(congruence(metric, initial))
                basis = matmul(initial, reduction)
                p, covered = cell_probability(metric, basis, target_points)
                cached[initial] = p, covered, basis
            total_good += p
            basis_records.append({'basis_index': index, 'good_probability': str(p),
                                  'covered_targets': covered, 'kernel_basis': basis})
            if p:
                audit = audit_support(metric, basis, (1,)+(0,)*31, bound)
                assert audit['tree_complete'] and audit['verified_good_mass'] == p
                break
        full_zero = len(basis_records) == 64 and total_good == 0
        record = {'profile_index': profile_index, 'profile': profiles[profile_index],
                  'exposing_normal': h, 'weight_W': weight, 'R_minimum': minimum_r,
                  'base_coefficient_t': t, 'primitive_minimum_B': bound,
                  'certified_kernel_lower_bound': bound+1,
                  'certified_nonbase_C_lower_bound': 5*t+4*weight,
                  'target_count': len(target_points), 'target_points': target_points,
                  'metric': metric, 'basis_audits': basis_records,
                  'full_zero_success': full_zero,
                  'mixture_success_lower_bound': str(total_good/64)}
        records.append(record)
        result = {'scope': 'One exact representative per exposed profile; not whole normal-cone coverage',
                  'base_sha256': hashlib.sha256(base_source.read_bytes()).hexdigest(),
                  'complete_minima_sha256': hashlib.sha256(point_source.read_bytes()).hexdigest(),
                  'profiles': profiles, 'nonvertex_certificates': nonvertices,
                  'exposed_vertices': len(normals), 'tested_vertices': len(records),
                  'records': records, 'full_zero_success_found': full_zero,
                  'uniform_coverage_proved': False, 'quasipolynomial_exact_svp_proved': False}
        output_path.write_text(json.dumps(result, default=str, indent=2)+'\n')
        print(json.dumps({'profile': profile_index, 'B': bound, 'bases': len(basis_records),
                          'success_lower_bound': str(total_good/64), 'full_zero': full_zero,
                          'seconds': round(time.monotonic()-started, 2)}), flush=True)
        if full_zero:
            found_counterexample = True
            break
    print(json.dumps({'tested': len(records), 'full_zero_success_found': found_counterexample,
                      'elapsed_seconds': round(time.monotonic()-started, 2)}), flush=True)


def replay_counterexample():
    """Full supports certify failure without using completeness of S."""
    directory = Path(__file__).parent
    probe_path = Path(__file__).with_suffix('.json')
    data = json.loads(probe_path.read_text())
    record = data['records'][-1]
    assert record['full_zero_success'] and len(record['basis_audits']) == 64
    base = json.loads((directory/'nonfree_class.json').read_text())
    g, j = tuple(map(tuple, base['gram'])), tuple(map(tuple, base['action']))
    assert base['minimum'] == 3 and base['kernel_minimum'] == 4
    metric = tuple(map(tuple, record['metric']))
    witness = tuple(min(record['target_points'], key=lambda v: (sum(abs(x) for x in v),
                                                             sum(x*x for x in v), v)))
    delta = (1,)+(0,)*31
    assert energy(g, witness) == 3 and energy(metric, witness) == 19
    pi = add(identity(32), scale(-1, j))
    pinv = inverse(pi)
    coset_coordinates = matrix_vector(pinv, tuple(x-y for x, y in zip(witness, delta)))
    assert all(x.denominator == 1 for x in coset_coordinates)
    powers = [identity(32)]
    for _ in range(12):
        powers.append(matmul(powers[-1], j))
    filters = [add(identity(32), scale(sign, powers[exponent]))
               for exponent, sign in ((4, 1), (8, -1), (10, 1), (12, 1))]
    reconstructed = g
    for f in filters:
        assert determinant(f) != 0
        reconstructed = add(reconstructed, congruence(g, f))
        assert energy(g, matrix_vector(f, witness)) == 4
    assert reconstructed == metric
    cache, basis_checks = {}, []
    for item in record['basis_audits']:
        basis = tuple(tuple(F(x) for x in row) for row in item['kernel_basis'])
        if basis not in cache:
            relative_basis = matmul(pinv, basis)
            assert all(x.denominator == 1 for row in relative_basis for x in row)
            assert abs(determinant(relative_basis)) == 1
            audit = audit_support(metric, basis, delta, 19, node_limit=65536)
            assert audit['tree_complete'] and audit['visited_mass'] == 1
            assert audit['verified_good_mass'] == 0 and audit['minimum_found'] > 19
            cache[basis] = audit
        audit = cache[basis]
        basis_checks.append({'basis_index': item['basis_index'], 'complete': True,
                             'basis_is_exactly_K': True, 'leaves': audit['leaves'],
                             'minimum_output_energy': int(audit['minimum_found']), 'good_mass': '0'})
    report = {
        'all_exact_checks_passed': True,
        'counterexample_scope': 'Fixed 2n binary-unit deterministic exact-LLL nearest-plane proposal only',
        'primitive_minimum': 19, 'kernel_lower_bound': 20,
        'exact_witness': witness, 'witness_base_energy': 3,
        'witness_coset_coordinates': [int(x) for x in coset_coordinates],
        'witness_filter_energies': [4, 4, 4, 4],
        'full_support_independent_of_complete_minimum_set': True,
        'basis_count': 64, 'distinct_kernel_bases': len(cache),
        'basis_checks': basis_checks, 'full_mixture_good_mass': '0',
        'base_certificate_scope': 'Uses separately verified original minimum3 and kernel minimum4',
        'profile_probe_sha256': hashlib.sha256(probe_path.read_bytes()).hexdigest(),
        'deterministic_lll_source_sha256': hashlib.sha256((directory/'deterministic_gram_lll.py').read_bytes()).hexdigest(),
        'full_exact_svp_refuted': False,
    }
    (directory/'profile_cover_counterexample.json').write_text(json.dumps(report, default=str, indent=2)+'\n')
    print(json.dumps({'all_exact_checks_passed': True, 'bases': 64, 'distinct': len(cache),
                      'leaf_counts': sorted(set(a['leaves'] for a in cache.values())),
                      'minimum_output_energies': sorted(set(int(a['minimum_found']) for a in cache.values())),
                      'all_good_mass_zero': True}), flush=True)


if __name__ == '__main__':
    if sys.argv[1:] == ['--replay-counterexample']:
        replay_counterexample()
    else:
        assert not sys.argv[1:]
        main()
