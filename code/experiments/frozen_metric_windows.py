"""Verify retrospective chart certificates on the 12 frozen nonfree metrics.

Uses input Gram matrices and root actions, the original rational coordinate
basis, and two specified candidate gauges. No shortest vector or minimum is
read. This checks eligibility for the quantum theorem by classical arithmetic.
"""
import json
from pathlib import Path

from sympy import Matrix, Rational, ZZ, eye, ilcm, prod
from sympy.matrices.normalforms import smith_normal_form


DATA = Path(__file__).resolve().parent
LOWER = [7, 10, 9, 4, 12, 5, Rational(5, 2), 6, 5, 4, 4, 6]


def load(name):
    return json.loads((DATA / (name + ".json")).read_text())


def indices(basis):
    """Both quotient orders from the Smith entries of a rational basis."""
    d = ilcm(*(entry.q for entry in basis))
    smith = smith_normal_form(d * basis, domain=ZZ)
    entries = [abs(entry / d) for entry in smith.diagonal()]
    return prod(entry.p for entry in entries), prod(entry.q for entry in entries)


def positive(matrix):
    # Its eigenvalues are real. All coefficients of det(t I + M) are
    # strictly positive iff every eigenvalue of M is strictly positive.
    return all(c > 0 for c in (-matrix).charpoly().all_coeffs())


def main():
    raw = load("nonfree_input")
    basis = Matrix(raw["coefficient_basis_numerator"]) / raw["basis_denominator"]
    n = basis.rows
    shift = Matrix(n, n, lambda i, j: 1 if i == j + 1 else
                   (-1 if i == 0 and j == n - 1 else 0))
    gauges = [eye(n), eye(n) + shift ** 5 + shift ** 14]
    models = []
    for gauge in gauges:
        model = gauge * basis
        models.append((model, model.T * model, indices(model)))
    seen = set()
    for case in load("acquisition_inputs") + load("ramified_flag_holdout_inputs"):
        if not case["id"].startswith("fresh-nonfree-"):
            continue
        seed = int(case["id"].split("-")[-1])
        assert seed not in seen
        seen.add(seed)
        model, base_gram, quotient_orders = models[int(seed == 6)]
        gram, action = Matrix(case["G"]), Matrix(case["J"])
        assert shift * model == model * action
        lower = LOWER[seed]
        assert positive(gram - lower * base_gram)
        assert positive(32 * lower * base_gram - gram)
        print(f"seed {seed}: spectrum in ({lower}, {32*lower}), indices {quotient_orders}")
    assert seen == set(range(12))


if __name__ == "__main__":
    main()
