"""Exact finite checks for the tensor CRT/QFT factorization.

All checks use integers and modular exponents of a formal 2n-th root of
unity. No floating-point circuit simulation or unknown-vector preparation
is used. This checks an algebraic quantum operation, not an SVP algorithm.
"""
from pathlib import Path
import json

from scalar_schur import identity, matmul, matrix_vector, scale
from tensor_etale import etale_matrix
from sunit_probe import determinant


def check(n):
    phi = etale_matrix(n)
    transpose = tuple(zip(*phi))
    assert matmul(transpose, phi) == scale(n, identity(n*n))
    assert matmul(phi, transpose) == scale(n, identity(n*n))
    assert abs(determinant(phi)) == n**(n*n//2)
    seen = set()
    for t in range(n):
        for s in range(n):
            g = ((2*s+1)*pow(2*t+1, -1, 2*n)) % (2*n)
            assert g % 2 == 1
            image = ((g-1)//2, t)
            assert image not in seen
            seen.add(image)
            assert ((2*t+1)*g) % (2*n) == 2*s+1
            for i in range(n):
                for j in range(n):
                    exponent = (i+g*j) % (2*n)
                    k, negative = exponent % n, exponent >= n
                    # Both sides have amplitude 1/n in
                    # (I tensor F) Phi/sqrt(n) = P (F tensor F).
                    left_phase = ((2*t+1)*k + n*negative) % (2*n)
                    right_phase = ((2*t+1)*i+(2*s+1)*j) % (2*n)
                    assert left_phase == right_phase
    x = tuple((i % 5)-2 for i in range(n*n))
    y = matrix_vector(phi, x)
    assert matrix_vector(transpose, y) == tuple(n*z for z in x)
    outside = (1,)+(0,)*(n*n-1)
    residues = matrix_vector(transpose, outside)
    assert any(z % n for z in residues)
    return {'degree_n': n, 'Hilbert_dimension': n*n,
            'exact_orthogonality_PhiT_Phi_equals_nI': True,
            'exact_QFT_factorization_phase_checks': n**4,
            'frequency_permutation_bijective': True,
            'integral_image_index': n**(n*n//2),
            'cokernel_exponent_divides': n,
            'integer_glue_roundtrip_verified': True,
            'independent_component_unit_vector_rejected': True}


def main():
    records = [check(n) for n in (2, 4, 8)]
    output = {'all_exact_checks_passed': True, 'records': records,
              'arithmetic': 'Integers and exact phases modulo 2n; no floating point',
              'encoding': 'Amplitude-encoded canonical coefficient-index registers',
              'unknown_short_vector_prepared': False,
              'arbitrary_input_basis_conversion_free': False,
              'quasipolynomial_exact_svp_proved': False}
    Path(__file__).with_suffix('.json').write_text(json.dumps(output, indent=2)+'\n')
    print(json.dumps({'all_exact_checks_passed': True,
                      'degrees': [r['degree_n'] for r in records],
                      'exact_phase_checks': sum(r['exact_QFT_factorization_phase_checks'] for r in records),
                      'unknown_short_vector_prepared': False}))


if __name__ == '__main__':
    main()
