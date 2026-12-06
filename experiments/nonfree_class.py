"""Unconditional exact certificate for WITTPIC_ALLOCATION.md.

PARI proposed the data, but the replay uses no PARI, class-group oracle,
floating-point decisions, or GRH assumption. Ideal containment is checked
by residue and Hensel congruences and equality follows from exact indices.
Small-energy absence uses complete rational-LDL enumeration.
"""
from fractions import Fraction
from math import gcd
from pathlib import Path
import json

from gibbs_lift import energy_histogram
from scalar_schur import (
    add, congruence, energy, identity, inverse, matmul, matrix_vector,
    power, scale, shift_matrix, transpose,
)
from sunit_probe import determinant, multiplication_matrix


def evaluate_mod(coefficients, root, modulus):
    result = 0
    for coefficient in reversed(coefficients):
        result = (result * root + coefficient) % modulus
    return result


def hensel_root(n, p, root, exponent):
    assert pow(root, n, p) == p - 1
    modulus = p
    for _ in range(1, exponent):
        value = root ** n + 1
        assert value % modulus == 0
        derivative = n * pow(root, n - 1, p) % p
        assert gcd(derivative, p) == 1
        digit = -(value // modulus) * pow(derivative, -1, p) % p
        root += digit * modulus
        modulus *= p
        assert pow(root, n, modulus) == modulus - 1
    return root, modulus


def replay(data):
    n, p = data["field_degree"], data["prime"]
    root, conjugate_root = data["root"], data["conjugate_root"]
    assert (n, p, root, conjugate_root) == (32, 193, 94, 154)
    assert root * conjugate_root % p == 1
    assert all(p % d for d in range(2, 14))  # 193 is prime; sqrt(193)<14.
    roots = tuple(a for a in range(1, p) if pow(a, n, p) == p - 1)
    assert len(roots) == n and root in roots and conjugate_root in roots
    denominator = data["basis_denominator"]
    assert denominator == p
    numerator = tuple(map(tuple, data["coefficient_basis_numerator"]))
    assert len(numerator) == n and all(len(row) == n for row in numerator)
    b = scale(Fraction(1, denominator), numerator)
    rational_g = matmul(transpose(b), b)
    assert all(z.denominator == 1 for row in rational_g for z in row)
    g = tuple(tuple(int(z) for z in row) for row in rational_g)
    assert determinant(g) == 1
    assert abs(determinant(numerator)) == p ** n
    action = matmul(inverse(b), matmul(shift_matrix(n), b))
    assert all(z.denominator == 1 for row in action for z in row)
    action = tuple(tuple(int(z) for z in row) for row in action)
    assert congruence(g, action) == g
    assert power(action, n) == scale(-1, identity(n))
    # Check pI = pP/Pbar. Its proposed basis has norm p^n.
    # All roots except the conjugate root have multiplicity >=1; root has >=2.
    root2, modulus2 = hensel_root(n, p, root, 2)
    for column in zip(*numerator):
        assert all(evaluate_mod(column, a, p) == 0
                   for a in roots if a != conjugate_root)
        assert evaluate_mod(column, root2, modulus2) == 0
    # These conditions define an ideal of index p^n. Norm(I)=1 from det G=1,
    # so containment is equality. The checked action ensures I is R-stable.
    beta = tuple(data["seventeenth_power_generator"])
    norm_beta = determinant(multiplication_matrix(beta))
    assert norm_beta == p ** 17
    lifted, modulus = hensel_root(n, p, root, 17)
    assert modulus == p ** 17 and evaluate_mod(beta, lifted, modulus) == 0
    # Equal-index containment now proves beta R = P^17 exactly.
    histogram, nodes = energy_histogram(g, 2, node_limit=100000)
    assert dict(histogram) == {0: 1}
    witness = tuple(data["norm_three_witness_in_basis"])
    assert energy(g, witness) == 3
    pi = add(identity(n), scale(-1, action))
    preimage = matrix_vector(inverse(pi), witness)
    assert any(z.denominator != 1 for z in preimage)
    kernel_g = congruence(g, pi)
    assert all(kernel_g[i][i] % 2 == 0 for i in range(n))
    rotated = witness
    g_witness = matrix_vector(g, witness)
    kernel_witness = None
    for _ in range(1, n):
        rotated = matrix_vector(action, rotated)
        pairing = sum(a * c for a, c in zip(g_witness, rotated))
        if abs(pairing) == 1:
            kernel_witness = tuple(a - pairing * c for a, c in zip(witness, rotated))
            break
    assert kernel_witness is not None and energy(g, kernel_witness) == 4
    kernel_preimage = matrix_vector(inverse(pi), kernel_witness)
    assert all(z.denominator == 1 for z in kernel_preimage)
    # Original minimum 3 and even kernel energies imply kernel minimum >=4.
    # The explicit kernel witness proves equality and the decoder promise.
    return {"field_degree": n, "ring_rank": 1, "gram_determinant": 1,
            "minimum": 3, "kernel_minimum": 4,
            "kernel_norm_four_witness": kernel_witness,
            "norm_three_witness": witness,
            "all_energy_at_most_two_points": dict(histogram),
            "exact_exclusion_nodes": nodes,
            "beta_norm": str(norm_beta),
            "hensel_root_mod_prime_power": str(lifted),
            "hensel_modulus": str(modulus),
            "ideal_ratio_identity_verified_by_containment_and_index": True,
            "seventeenth_power_principal_certificate_verified": True,
            "polarized_class_order_from_power_and_norm_one_absence": 17,
            "ordinary_class_order_from_principality_square_argument": 17,
            "nonfree_over_cyclotomic_ring": True,
            "conditional_class_group_data_used": False,
            "gram": g, "action": action,
            "all_checks_passed": True}


def main():
    source = Path(__file__).with_name("nonfree_class_data.json")
    result = replay(json.loads(source.read_text()))
    target = Path(__file__).with_suffix(".json")
    target.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({key: result[key] for key in
                      ("all_checks_passed", "field_degree", "gram_determinant",
                       "minimum", "exact_exclusion_nodes",
                       "ordinary_class_order_from_principality_square_argument",
                       "conditional_class_group_data_used")}))


if __name__ == "__main__":
    main()
