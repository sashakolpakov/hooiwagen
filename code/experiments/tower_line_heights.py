"""Check determinant ratios along one occupied cyclotomic tower line.

The native replay first recovers f using reordered_prime_witness.search_rows.
It then measures C_j = Z[zeta^(2^j)] f inside the principal ideal (f).
These post-recovery measurements do not select a target in the original ideal.

The second replay uses the explicit Riesz metrics with minimizer 1. Pass
--riesz-degrees 8 16 32 to change the default degrees 32 and 64.
"""

import argparse
import json

from flint import fmpz, fmpz_mat, fmpz_poly

from reordered_prime_witness import certify_through_six, search_rows
from scattered_residue_replay import energy, evaluate, rotate


DISPLAY_SCALE = 10_000


def ratio_bounds(numerator, denominator, degree):
    """Enclose (numerator/denominator)^(1/degree) in exact decimal-grid units."""
    scaled = numerator * DISPLAY_SCALE**degree
    low = int(fmpz(scaled // denominator).root(degree))
    assert denominator * low**degree <= scaled < denominator * (low+1)**degree
    return [low, low+1]


def tower_certificate(gram, minimum, threshold):
    """Use the even-index principal minor for each inherited power basis."""
    degree = gram.nrows()
    if degree < 2 or degree & (degree-1) or gram.ncols() != degree:
        raise ValueError("expected a square Gram matrix of power-of-two degree")
    assert gram == gram.transpose() and int(gram[0, 0]) == minimum
    determinants = []
    while True:
        determinant = int(gram.det())
        assert determinant > 0
        determinants.append(determinant)
        if gram.nrows() == 1:
            break
        even = range(0, gram.nrows(), 2)
        gram = fmpz_mat([[gram[i, j] for j in even] for i in even])
    assert determinants[-1] == minimum

    edges = []
    m = degree
    for parent, child in zip(determinants, determinants[1:]):
        # g(child)/g(parent) = (child^2/parent)^(1/m).
        assert parent <= child**2
        passes = child**2 * threshold[1]**m < parent * threshold[0]**m
        edges.append({
            "parent_degree": m, "strictly_below_threshold": passes,
            "ratio_interval_units": ratio_bounds(child**2, parent, m),
        })
        m //= 2

    # 33/20 > sqrt(e). This comparison uses only integers.
    global_numerator = minimum**degree
    global_denominator = determinants[0]
    return {
        "degree": degree, "minimum": minimum, "gram_determinants": determinants,
        "strict_edge_threshold": list(threshold), "interval_unit_denominator": DISPLAY_SCALE,
        "edges": edges, "all_edges_pass": all(edge["strictly_below_threshold"] for edge in edges),
        "global_ratio_interval_units": ratio_bounds(global_numerator, global_denominator, degree),
        "global_ratio_above_33_over_20": global_numerator * 20**degree > global_denominator * 33**degree,
    }


def native_replay():
    n, prime, omega = 128, 5233184513, 3567123032
    charts, word = search_rows(n, prime, omega)
    assert evaluate(word, omega, prime) == 0 and energy(word) == 7
    assert min(charts, key=lambda chart: chart["energy"])["exponent"] == 3
    lower = certify_through_six(n, prime, omega)
    assert energy(word) == lower["excluded_through"] + 1
    # The coefficient Gram of the principal ideal (f) is the row Gram of
    # multiplication by f. The minimizing word lies in both (f) and P.
    rows = fmpz_mat([rotate(word, k) for k in range(n)])
    proof = tower_certificate(rows * rows.transpose(), energy(word), (43, 28))
    assert proof["all_edges_pass"] and proof["global_ratio_above_33_over_20"]
    return {
        "input": [n, prime, omega], "acquisition_charts": charts, "native_lower_bound": lower,
        "word_nonzero_coefficients": [[i, x] for i, x in enumerate(word) if x],
        "principal_ideal_of_recovered_word": proof,
    }


def riesz_replay(n):
    if n < 2 or n & (n-1):
        raise ValueError("Riesz degree must be a power of two at least 2")
    x = fmpz_poly([0, 1])
    modulus = x**n + 1
    weight = fmpz_poly([1])
    step = 1
    while step < n:
        # X^{-s} = -X^{n-s} modulo X^n+1, including s=n/2.
        weight = (weight * (3 + x**step - x**(n-step))) % modulus
        step *= 2
    coefficients = [int(weight[i]) for i in range(n)]
    gram = fmpz_mat([rotate(coefficients, k) for k in range(n)])
    # In the ramified valuation proof, the lower bound for valuation zero
    # is sum 2^popcount(u), it increases with valuation, and 1 attains it.
    minimum = 3**(n.bit_length()-1)
    assert sum(1 << u.bit_count() for u in range(n)) == minimum
    proof = tower_certificate(gram, minimum, (6, 5))
    assert proof["all_edges_pass"]
    if n >= 32:
        assert proof["global_ratio_above_33_over_20"]
    return proof


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--riesz-degrees", type=int, nargs="+", default=[32, 64],
                        help="power-of-two degrees for the Riesz family")
    args = parser.parse_args()
    print(json.dumps({"native": native_replay(), "riesz": [riesz_replay(n) for n in args.riesz_degrees]},
                     indent=2))
