"""Verify the finite seed data and the per-axis polynomial search."""

from itertools import product
from pathlib import Path
import sys

from flint import fmpz_mat
from sympy import Matrix, diag, eye

from polynomial_ritz_word import polynomial_ritz_word

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE / "lll-ritz-cube"))
from verify import read_basis


def seed_parameters():
    rows = fmpz_mat(read_basis(BASE / "lll-ritz-cube" / "cube128.txt.gz"))
    gram = rows * rows.transpose()
    inverse = gram.inv()
    dual_diagonal = [int(inverse[i, i]) for i in range(128)]
    assert all(inverse[i, i] == dual_diagonal[i] for i in range(128))
    products = [int(gram[i, i]) * dual_diagonal[i] for i in range(128)]
    maximum = max(products)
    weighted_sum = sum(int(gram[i, j])**2 * dual_diagonal[i] * dual_diagonal[j]
                       for i in range(128) for j in range(128))
    assert (products.index(maximum), maximum, min(dual_diagonal)) == (15, 25777903936, 218)
    assert weighted_sum == 4378094713014499758384 and weighted_sum < 9 * maximum**2
    print("seed max primal-dual product:", maximum, "minimum dual diagonal:", min(dual_diagonal))
    print("weighted squared Frobenius norm:", weighted_sum)


def rectangular_control():
    # Each two-dimensional cheap block is the Gram of a unimodular cube basis.
    cheap = diag(Matrix([[2, 3], [3, 5]]), Matrix([[2, 3], [3, 5]]))
    shift = Matrix([[0, 0, 0, -1], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]])
    expensive = 864 * (3 * eye(4) + shift + shift.T)
    gram = diag(cheap, expensive)
    for degree in (1, 3):
        result = polynomial_ritz_word(gram.tolist(), degree=degree, rectangular=True)
        radii = result["grid_radii"]
        assert radii == (3, 2, 3, 2, 0, 0, 0, 0)
        assert result["ritz_floor"] == {1: 25, 3: 11}[degree]
        assert result["energy"] == 2 and not any(result["raw_word"][4:])
        amplitude = result["amplitude"]
        mass = value = 0
        actual = None
        for word in product(*(range(-r, r + 1) for r in radii)):
            vector = Matrix(word)
            energy = int(vector.dot(gram * vector))
            if any(word) and (actual is None or energy < actual):
                actual = energy
            polynomial = sum(c * monomial(word, powers) for powers, c in amplitude.items())
            mass += polynomial**2
            value += energy * polynomial**2
        assert actual == 1 and mass > 0
        assert result["ritz_floor"] * mass <= value <= result["ritz_ceiling"] * mass
        print("degree", degree, "Ritz floor", result["ritz_floor"],
              "retained energy", result["energy"], "exact minimum", actual)


def monomial(word, powers):
    result = 1
    for x, exponent in zip(word, powers):
        result *= x**exponent
    return result


if __name__ == "__main__":
    seed_parameters()
    rectangular_control()
