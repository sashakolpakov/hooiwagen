"""Discover a norm-three vector of a nonfree ideal using correlations.

Inputs are the ideal P/Pbar, the coefficient metric, and the primitive bound.
No short vector or correlation of a short vector is read by the search.
The general search is incomplete unless its growing budgets are exhausted:
PARI class-group/unit algorithms propose candidates; returned points receive
independent rational verification.  This is a discovery experiment, not a
uniform quasipolynomial algorithm or a certified negative-answer algorithm.
"""
import argparse
from ast import literal_eval
from fractions import Fraction
from pathlib import Path
import json
import subprocess

from correlation_search import l1_shell, relative_norm
from exact_svp import ldl
from scalar_schur import (
    add, congruence, energy, identity, inverse, matmul, matrix_vector,
    scale, shift_matrix, transpose,
)
from sunit_probe import determinant, multiplication_matrix


class PariProposal:
    def __init__(self, degree, prime, root, conjugate_root):
        self.process = subprocess.Popen(
            ["gp", "-fq"], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, text=True, bufsize=1)
        source = Path(__file__).with_suffix(".gp").resolve()
        # PARI can restart its parser after changing the stack limit; keep
        # the following read on its own input line.
        self._send('default(parisizemax,1000000000);')
        self._send(f'read("{source}");')
        self._send(f'rumor_init({degree},{prime},{root},{conjugate_root});'
                   'print("RUMOR ",1);')
        assert self._read() == 1

    def _send(self, command):
        self.process.stdin.write(command + "\n")
        self.process.stdin.flush()

    def _read(self):
        while True:
            line = self.process.stdout.readline()
            if not line:
                raise RuntimeError("PARI exited without a proposal result")
            if line.startswith("RUMOR "):
                return literal_eval(line[6:])
            if "***" in line and "Warning" not in line:
                raise RuntimeError("PARI proposal failed: " + line.rstrip())

    def propose(self, sigma, width_budget):
        self._send(f"rumor_emit({list(sigma)},{width_budget});")
        return self._read()

    def close(self):
        if self.process.poll() is None:
            self._send("quit;")
            self.process.communicate(timeout=10)


def search(degree, prime, root, conjugate_root, bound, primitive_parity,
           candidate_budget=2000, width_budget=8):
    """Search increasing L1 shells, with PARI proposals at positive sigma.

    The endpoint n*bound is the promised correlation coefficient bound.
    Reaching a budget or exhausting PARI's proposals is never reported as
    an absence proof.  A returned point is independently checked by main.
    """
    half, lower = degree // 2, bound // 2 + 1
    counts = {"correlation_candidates": 0, "positive_correlations": 0,
              "allocations_tried": 0, "principal_proposals": 0,
              "unit_norm_proposals": 0, "allocation_width_skips": 0}
    pari = PariProposal(degree, prime, root, conjugate_root)
    try:
        for mass in range(lower, degree * bound + 1):
            for c in range(lower, bound + 1):
                if c % 2 != primitive_parity or mass < c or (mass-c) % 2:
                    continue
                for off in l1_shell(half-1, (mass-c)//2, c-lower):
                    counts["correlation_candidates"] += 1
                    if counts["correlation_candidates"] > candidate_budget:
                        raise RuntimeError("Candidate budget exceeded; no absence claim")
                    sigma = (c,) + off + (0,) + tuple(-z for z in reversed(off))
                    try:
                        ldl(multiplication_matrix(sigma))
                    except ValueError:
                        continue
                    counts["positive_correlations"] += 1
                    proposal = pari.propose(sigma, width_budget)
                    counts["allocations_tried"] = proposal[4]
                    counts["principal_proposals"] = proposal[5]
                    counts["unit_norm_proposals"] = proposal[6]
                    if proposal[0] == -1:
                        counts["allocation_width_skips"] += 1
                    if proposal[0] != 1:
                        continue
                    denominator, numerator = proposal[8:]
                    vector = tuple(Fraction(z, denominator) for z in numerator)
                    assert relative_norm(vector) == sigma
                    assert sum(z*z for z in vector) == c <= bound
                    return vector, {"bound": bound, "sigma": sigma,
                                    "correlation_mass_found": mass,
                                    "candidate_prime_pairs": proposal[1],
                                    "candidate_allocations_total": proposal[2],
                                    "candidate_forced_self_conjugate_factors": proposal[3],
                                    "candidate_allocation_width": proposal[7],
                                    "allocation_width_budget": width_budget,
                                    **counts}
        raise RuntimeError("PARI proposals exhausted; no absence claim")
    finally:
        pari.close()


def poly_mod(coefficients, divisor, p):
    coefficients = [z % p for z in coefficients]
    while coefficients and not coefficients[-1]:
        coefficients.pop()
    leading_inverse = pow(divisor[-1], -1, p)
    while len(coefficients) >= len(divisor):
        multiplier = coefficients[-1] * leading_inverse % p
        shift = len(coefficients)-len(divisor)
        for i, z in enumerate(divisor):
            coefficients[shift+i] = (coefficients[shift+i]-multiplier*z) % p
        while coefficients and not coefficients[-1]:
            coefficients.pop()
    return tuple(coefficients)


def certify_allocation(vector, b, sigma):
    """Exact prime ideals and winning allocation; no PARI or class group."""
    n, p = len(vector), 31
    assert n == 32
    norm_sigma = determinant(multiplication_matrix(sigma))
    assert norm_sigma == p**8
    phi = (1,) + (0,)*(n-1) + (1,)
    factors = []
    for a in range(p):
        for constant in range(1, p):
            # Nonsquare discriminant certifies that this monic quadratic
            # defines a prime ideal of residue degree two.
            if pow((a*a-4*constant) % p, (p-1)//2, p) != p-1:
                continue
            f = (constant, a, 1)
            if not poly_mod(phi, f, p) and not poly_mod(sigma, f, p):
                factors.append(f)
    assert len(factors) == 4
    remaining, pairs = set(factors), []
    while remaining:
        f = min(remaining)
        constant_inverse = pow(f[0], -1, p)
        fb = (constant_inverse, f[1]*constant_inverse % p, 1)
        assert fb != f and fb in remaining
        remaining.remove(f)
        remaining.remove(fb)
        pairs.append((f, fb))
    # v*Ibar is the integral allocation ideal, since I*Ibar = R.
    conjugation = tuple(tuple(int(i == j == 0)-int(i > 0 and j == n-i)
                              for j in range(n)) for i in range(n))
    denominator = 193
    assert all((denominator*z).denominator == 1 for z in vector)
    mv = scale(Fraction(1, denominator),
               multiplication_matrix(tuple(int(denominator*z) for z in vector)))
    allocation = matmul(mv, matmul(conjugation, b))
    assert all(z.denominator == 1 for row in allocation for z in row)
    allocation = tuple(tuple(map(int, row)) for row in allocation)
    assert abs(determinant(allocation)) == p**4
    columns = tuple(zip(*allocation))
    chosen = [f for f in factors
              if all(not poly_mod(column, f, p) for column in columns)]
    assert len(chosen) == 2
    assert all(sum(f in chosen for f in pair) == 1 for pair in pairs)
    return {"sigma_absolute_norm": str(norm_sigma),
            "residual_rational_prime": p,
            "residual_prime_quadratics_low_to_high": factors,
            "conjugate_prime_pairs": pairs,
            "winning_allocation_quadratics_low_to_high": chosen,
            "allocation_ideal_norm": p**4,
            "four_allocations_verified_without_pari": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true",
                        help="verify the stored positive certificate without invoking PARI")
    args = parser.parse_args()
    # This file contains only the input ideal and its basis. In particular
    # it has no shortest-vector witness, correlation, or class-order generator.
    data = json.loads(Path(__file__).with_name("nonfree_input.json").read_text())
    n, p = data["field_degree"], data["prime"]
    root, conjugate_root = data["root"], data["conjugate_root"]
    b = scale(Fraction(1, data["basis_denominator"]),
              tuple(map(tuple, data["coefficient_basis_numerator"])))
    rational_g = matmul(transpose(b), b)
    assert all(z.denominator == 1 for row in rational_g for z in row)
    g = tuple(tuple(int(z) for z in row) for row in rational_g)
    binv = inverse(b)
    rational_j = matmul(binv, matmul(shift_matrix(n), b))
    assert all(z.denominator == 1 for row in rational_j for z in row)
    j = tuple(tuple(int(z) for z in row) for row in rational_j)
    pi = add(identity(n), scale(-1, j))
    assert abs(determinant(pi)) == 2
    # The index-two kernel is even, whereas I is odd, so the only nonzero
    # quotient class has odd energy. This is derived from the input matrices.
    assert any(g[i][i] % 2 for i in range(n))
    kernel = congruence(g, pi)
    assert all(kernel[i][i] % 2 == 0 for i in range(n))
    if args.replay:
        result = json.loads(Path(__file__).with_suffix(".json").read_text())
        vector = tuple(Fraction(z, result["vector_denominator"])
                       for z in result["vector_numerator"])
    else:
        vector, result = search(n, p, root, conjugate_root, 3, 1)
    sigma = tuple(result["sigma"])
    assert relative_norm(vector) == sigma
    assert sum(z*z for z in vector) == 3
    coordinates = matrix_vector(binv, vector)
    assert all(z.denominator == 1 for z in coordinates)
    coordinates = tuple(map(int, coordinates))
    if args.replay:
        assert coordinates == tuple(result["vector_in_input_basis"])
    assert matrix_vector(b, coordinates) == vector
    assert energy(g, coordinates) == 3
    assert any(z.denominator != 1 for z in matrix_vector(inverse(pi), coordinates))
    result.update(certify_allocation(vector, b, sigma))
    result.update({
        "field_degree": n, "ring_rank": 1,
        "input_ideal": {"prime": p, "root": root, "conjugate_root": conjugate_root},
        "vector_denominator": p,
        "vector_numerator": tuple(int(p*z) for z in vector),
        "vector_in_input_basis": coordinates,
        "relative_norm_and_energy_checked_over_rationals": True,
        "input_ideal_membership_and_primitivity_checked_over_rationals": True,
        "short_vector_or_correlation_supplied_to_search": False,
        "pari_used_as_untrusted_proposal_engine": True,
        "pari_class_group_completeness_assumed_for_positive_certificate": False,
        "complete_negative_answer_algorithm": False,
        "universal_quasipolynomial_bound_proved": False,
        "all_checks_passed": True,
    })
    if not args.replay:
        Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({k: result[k] for k in (
        "all_checks_passed", "correlation_candidates", "positive_correlations",
        "allocations_tried", "principal_proposals", "correlation_mass_found")}))


if __name__ == "__main__":
    main()
