"""Exact integral child identities and minima, using the standard library.

Run: python3 experiments/integral_child_cuts.py
The recursive minimum certificates use Gram identities and disjoint
pairwise kernels, rather than exhaustion. The last degree-64 metric has
a separate injectivity/parity certificate. These are specified families.
"""

from fractions import Fraction
from itertools import combinations
from math import gcd
import json
from time import perf_counter

from native_cofactor import conjugate, multiply
from sunit_probe import determinant, multiplication_matrix


def unit(size):
    return (1,) + (0,) * (size - 1)


def rotate(vector, exponent):
    result = [0] * len(vector)
    for index, value in enumerate(vector):
        quotient, position = divmod(index + exponent, len(vector))
        result[position] = value * (-1 if quotient % 2 else 1)
    return tuple(result)


def add(*vectors):
    return tuple(map(sum, zip(*vectors)))


def scale(value, vector):
    return tuple(value * entry for entry in vector)


def embed(vector):
    return tuple(vector[index // 2] if index % 2 == 0 else 0
                 for index in range(2 * len(vector)))


def dot(first, second):
    return sum(a * b for a, b in zip(first, second))


def energy(weight, vector):
    return dot(vector, multiply(weight, vector))


def sigma(vector):
    return tuple(value * (-1 if index % 2 else 1)
                 for index, value in enumerate(vector))


def denominator(vector):
    result = 1
    for value in vector:
        divisor = Fraction(value).denominator
        result = result * divisor // gcd(result, divisor)
    return result


def inverse_three_minus(size):
    """Inverse of 3-Z-Z^-1, certified by exact multiplication."""
    middle = size // 2
    sequence = [0, 1]
    for _ in range(2, middle + 1):
        sequence.append(3 * sequence[-1] - sequence[-2])
    divisor = 3 * sequence[middle] - 2 * sequence[middle - 1]
    result = [Fraction(0)] * size
    for index in range(middle + 1):
        result[index] = Fraction(sequence[middle - index], divisor)
    for index in range(1, middle):
        result[size - index] = -result[index]
    polynomial = add(scale(3, unit(size)), scale(-1, rotate(unit(size), 1)),
                     scale(-1, rotate(unit(size), -1)))
    assert multiply(polynomial, result) == unit(size)
    return tuple(result)


def inverse_positive(weight):
    """Rational elimination with positive pivots; no numerical inversion."""
    size = len(weight)
    gram = multiplication_matrix(weight)
    assert all(gram[i][j] == gram[j][i] for i in range(size) for j in range(size))
    rows = [list(map(Fraction, row)) + [Fraction(index == 0)]
            for index, row in enumerate(gram)]
    for index in range(size):
        pivot = rows[index][index]
        assert pivot > 0
        for other in range(index + 1, size):
            coefficient = rows[other][index] / pivot
            if coefficient:
                for column in range(index + 1, size + 1):
                    rows[other][column] -= coefficient * rows[index][column]
            rows[other][index] = 0
    result = [Fraction(0)] * size
    for index in reversed(range(size)):
        result[index] = (rows[index][-1] - sum(rows[index][j] * result[j]
                         for j in range(index + 1, size))) / rows[index][index]
    assert multiply(weight, result) == unit(size)
    return tuple(result)


def child_atoms(size, index):
    """Images of one parent basis vector under a,b,a+b,a+eta*b."""
    position, odd = divmod(index, 2)
    atom = (position, 1)
    shifted = ((position + 1) % size, -1 if position + 1 == size else 1)
    return (None if odd else atom, atom if odd else None,
            atom, shifted if odd else atom)


def recursive_family(maximum=64):
    weight, minimum, reports = unit(2), 1, []
    size = 4
    while size <= maximum:
        child, child_minimum = weight, minimum
        factor = add(scale(3, unit(size)), rotate(unit(size), 1), rotate(unit(size), -1))
        weight = multiply(embed(child), factor)
        child_gram, gram = multiplication_matrix(child), multiplication_matrix(weight)
        atoms = [child_atoms(size // 2, index) for index in range(size)]
        for i in range(size):
            for j in range(size):
                rhs = sum(first[1] * second[1] * child_gram[first[0]][second[0]]
                          for first, second in zip(atoms[i], atoms[j])
                          if first is not None and second is not None)
                assert gram[i][j] == rhs
        # Every pair of maps has zero common kernel. Thus a nonzero
        # parent has at least three nonzero child outputs.
        maps = [[[0] * size for _ in range(size // 2)] for _ in range(4)]
        for column, images in enumerate(atoms):
            for mapping, image in zip(maps, images):
                if image is not None:
                    mapping[image[0]][column] = image[1]
        kernel_determinants = [abs(determinant(maps[i] + maps[j]))
                               for i, j in combinations(range(4), 2)]
        assert all(kernel_determinants)
        minimum = 3 * child_minimum
        assert energy(weight, unit(size)) == minimum

        ratio = add(scale(6, inverse_three_minus(size)), scale(-1, unit(size)))
        assert multiply(ratio, sigma(weight)) == weight
        assert denominator(ratio) > 1
        reports.append({"degree": size, "minimum_squared_norm": minimum,
                        "four_term_gram_identity": True,
                        "pairwise_kernel_determinants": kernel_determinants,
                        "alpha_over_sigma_alpha_denominator": denominator(ratio),
                        "no_integral_sigma_semilinear_isometry": True})
        size *= 2
    return reports


def finite_metric():
    size, child_size, j = 64, 32, 2
    one, child_one = unit(size), unit(child_size)
    difference = add(one, scale(-1, rotate(one, 2 * j)))
    operator = multiply(add(one, rotate(one, 1)), difference)
    weight = add(scale(2, one), multiply(operator, conjugate(operator)))
    operator_gram, gram = multiplication_matrix(operator), multiplication_matrix(weight)
    for i in range(size):
        for k in range(size):
            assert gram[i][k] == (2 if i == k else 0) + sum(
                operator_gram[row][i] * operator_gram[row][k] for row in range(size))
    operator_det = abs(determinant(operator_gram))
    assert operator_det == 32
    assert all(sum(operator_gram[row][i] ** 2 for row in range(size)) % 2 == 0
               for i in range(size))
    # Injectivity and even integral output energy imply >=2 for every
    # nonzero input. Inputs of coefficient norm >=2 therefore cost >=6;
    # every signed coefficient unit costs exactly six.
    assert all(energy(weight, rotate(one, i)) == 6 for i in range(size))

    w = add(scale(2, child_one), scale(-1, rotate(child_one, j)),
            scale(-1, rotate(child_one, -j)))
    diagonal = add(scale(2, child_one), scale(2, w))
    cross = add(w, rotate(w, 1))
    a_gram, c_gram = multiplication_matrix(diagonal), multiplication_matrix(cross)
    for i in range(child_size):
        for k in range(child_size):
            assert gram[2 * i][2 * k] == gram[2 * i + 1][2 * k + 1] == a_gram[i][k]
            assert gram[2 * i][2 * k + 1] == c_gram[i][k]
    p = multiply(cross, scale(Fraction(1, 2), embed(inverse_three_minus(child_size // 2))))
    assert multiply(diagonal, p) == cross
    p_l1 = sum(map(abs, p))
    assert p_l1 == Fraction(2438, 2207) > 1
    b = (1, 1, 0, -1, -1, 0, 1, 1) + (0,) * (child_size - 8)
    old_psd_value = 2 * energy(diagonal, b) - 4 * dot(b, multiply(cross, b))
    assert old_psd_value == -4

    two_plus_eta = add(scale(2, child_one), rotate(child_one, 1), rotate(child_one, -1))
    norm_weight = add(multiply(diagonal, diagonal),
                      scale(-1, multiply(two_plus_eta, multiply(w, w))))
    assert multiply(weight, sigma(weight)) == embed(norm_weight)
    ratio = multiply(multiply(weight, weight), embed(inverse_positive(norm_weight)))
    assert multiply(ratio, sigma(weight)) == weight
    assert denominator(ratio) > 1
    return {"degree": size, "j": j, "minimum_squared_norm": 6,
            "gram_identity": "2*Id+B^T*B", "operator_determinant": operator_det,
            "all_operator_column_energies_even": True,
            "p_coefficient_l1": str(p_l1), "old_paired_psd_value": old_psd_value,
            "old_psd_witness_child_b": list(b[:8]),
            "alpha_over_sigma_alpha_denominator": denominator(ratio),
            "no_integral_sigma_semilinear_isometry": True}


def main():
    started = perf_counter()
    print(json.dumps({"status": "PASS", "recursive_family": recursive_family(),
                      "finite_metric": finite_metric(),
                      "elapsed_seconds": round(perf_counter() - started, 4),
                      "scope": "exact certificates for the displayed integral metric families"},
                     indent=2))


if __name__ == "__main__":
    main()
