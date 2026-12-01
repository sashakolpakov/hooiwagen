"""Exact etale tensor transport and a trace-power/integrality counterexample.

This checks small algebraic examples. It is not a tensor-SVP algorithm,
an entangled-vector lower bound, or a refutation of the overall goal.
"""
from fractions import Fraction as F
from pathlib import Path
import json

from arithmetic_descent import quartic_gram, quartic_svp
from binary_ramified import ring_multiply
from exact_svp import energy, transpose
from scalar_schur import congruence, identity, inverse, matmul, matrix_vector
from sunit_probe import determinant


def automorphism(x, exponent):
    n = len(x)
    assert exponent % 2 == 1
    result = [0]*n
    for i, c in enumerate(x):
        j = i*exponent % (2*n)
        result[j % n] += c*(-1 if j >= n else 1)
    return tuple(result)


def scalar_gram(alpha):
    n = len(alpha)
    basis = [tuple(int(i == j) for i in range(n)) for j in range(n)]
    return tuple(tuple(ring_multiply(alpha, ring_multiply(x, automorphism(y, 2*n-1)))[0]
                       for y in basis) for x in basis)


def etale_matrix(n):
    """x tensor y maps to (x tau_a(y))_a for all odd a mod2n."""
    result = [[0]*(n*n) for _ in range(n*n)]
    for a_index, a in enumerate(range(1, 2*n, 2)):
        for i in range(n):
            for j in range(n):
                exponent = (i+a*j) % (2*n)
                result[a_index*n+exponent % n][i*n+j] = -1 if exponent >= n else 1
    return tuple(map(tuple, result))


def main():
    index_checks = []
    for n in (2, 4, 8):
        transform = etale_matrix(n)
        index = abs(determinant(transform))
        assert index == n**(n*n//2)
        index_checks.append({'degree_n': n, 'tensor_dimension': n*n,
                             'integral_image_index': index})

    # Smallest gluing failure: (1,0) in Q(i) x Q(i) is not integral tensor.
    gaussian_preimage = matrix_vector(inverse(etale_matrix(2)), (1, 0, 0, 0))
    assert gaussian_preimage == (F(1, 2), F(0), F(0), F(-1, 2))
    assert sum(x*x for x in gaussian_preimage) == F(1, 2)

    n = 4
    alpha = (9, -4, 0, 4)
    g = scalar_gram(alpha)
    assert g == quartic_gram(9, -4)
    squared_alpha = ring_multiply(alpha, alpha)
    diagonal_g = scalar_gram(squared_alpha)
    assert diagonal_g == quartic_gram(113, -72)
    original_witness, original_certificate = quartic_svp(9, -4)
    powered_witness, powered_certificate = quartic_svp(113, -72)
    assert original_certificate['lambda1_squared'] == 9
    assert powered_certificate['lambda1_squared'] == 51

    samples = []
    for x in ((1, 0, 0, 0), (1, 1, 0, 0)):
        h = ring_multiply(alpha, ring_multiply(x, automorphism(x, 7)))
        component_energies = [ring_multiply(h, automorphism(h, a))[0] for a in (1, 3, 5, 7)]
        q = energy(g, x)
        diagonal = energy(diagonal_g, ring_multiply(x, x))
        assert F(sum(component_energies), 4) == q*q
        assert component_energies[0] == diagonal
        samples.append({'x': x, 'original_q': q, 'same_field_diagonal_energy': diagonal,
                        'all_twisted_component_energies': component_energies,
                        'full_average': q*q})
    assert samples[0]['original_q'] < samples[1]['original_q']
    assert samples[0]['same_field_diagonal_energy'] > samples[1]['same_field_diagonal_energy']

    transform = etale_matrix(4)
    component_grams = [scalar_gram(ring_multiply(alpha, automorphism(alpha, a)))
                       for a in (1, 3, 5, 7)]
    product_g = tuple(tuple(g[i//4][j//4]*g[i % 4][j % 4] for j in range(16))
                      for i in range(16))
    block_metric = tuple(tuple(F(component_grams[i//4][i % 4][j % 4], 4)
                              if i//4 == j//4 else F(0) for j in range(16)) for i in range(16))
    assert congruence(block_metric, transform) == product_g

    epsilon, one = (1, 1, 0, -1), (1, 0, 0, 0)
    tuple_components = (epsilon, one, one, epsilon)
    tuple_vector = sum(tuple_components, ())
    component_values = [energy(h, x) for h, x in zip(component_grams, tuple_components)]
    assert component_values == [51, 49, 49, 51]
    preimage = matrix_vector(inverse(transform), tuple_vector)
    assert any(x.denominator != 1 for x in preimage)
    assert energy(product_g, preimage) == energy(block_metric, tuple_vector) == 50
    report = {
        'all_exact_checks_passed': True,
        'etale_integral_index_checks': index_checks,
        'gaussian_idempotent_preimage': [str(x) for x in gaussian_preimage],
        'gaussian_relaxed_energy': '1/2',
        'gaussian_true_integral_tensor_minimum': 1,
        'rank_one_quartic_metric': {'alpha': alpha, 'gram': g,
                                   'original_minimum': 9, 'same_field_squared_metric_minimum': 51,
                                   'original_witness': original_witness, 'powered_witness': powered_witness},
        'trace_power_examples': samples,
        'full_metric_transport_verified': True,
        'independent_component_tuple': tuple_components,
        'component_energies': component_values,
        'relaxed_average_energy': 50,
        'fractional_tensor_preimage': [str(x) for x in preimage],
        'preimage_denominators': sorted(set(x.denominator for x in preimage)),
        'integral_tensor_compatibility_fails': True,
        'full_tensor_lattice_minimum_computed': False,
        'quasipolynomial_exact_svp_proved': False,
    }
    Path(__file__).with_suffix('.json').write_text(json.dumps(report, default=str, indent=2)+'\n')
    print(json.dumps({'all_exact_checks_passed': True,
                      'integral_indices': [r['integral_image_index'] for r in index_checks],
                      'ordering_reversal': [(r['original_q'], r['same_field_diagonal_energy']) for r in samples],
                      'inadmissible_tuple_energy': 50,
                      'preimage_denominators': report['preimage_denominators']}), flush=True)


if __name__ == '__main__':
    main()
