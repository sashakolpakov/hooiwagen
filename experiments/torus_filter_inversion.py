"""Invert an explicit torus-filter reading without a degree-L polynomial.

Run: python3 experiments/torus_filter_inversion.py [--n16]
Requires python-flint and neighboring exact LLL/shell helpers.

SEEDED replay: the harness uses a native LLL word f to construct the actual
rational power-basis coefficients of h=(sigma-1)(sigma+C)f multiplicatively.
The decoder receives those coefficients, n, B and the native ideal P only.
It never receives f or an evaluator whose closure contains f. C=64 is fixed;
sigma(zeta)=zeta**5 has order D=n/2 over Q(i). The source reading is fully
expanded, whereas the geometric inverse is evaluated by signed modular powers.

The filter loses Gaussian scaling. Recover the Gaussian line from a short
relation a*f+b*sigma(f)=0, intersect with the ORIGINAL native ideal, and
minimize there by exact binary reduction. Native optimality is independently
checked outside the decoder. This does not acquire h from a native input.

With L=C**D-1, choose the first split ell not dividing L with unit h values.
Enumerate at most ell-1 residue roots and Hensel-lift each. Wrong branches
can have zero kernel or fail the original energy cap; they are rejected.
The harness identifies actual inversions by an exact h comparison afterward.
Hensel steps and binary modular powers never have numerical length L.
"""

import argparse
import json
from collections import Counter
from itertools import count
from math import gcd
from time import perf_counter

from divisor_edge_certificate import first_shell
from flint import fmpq_poly, fmpz, fmpz_mat
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows

C = 64


def sigma(word):
    n = len(word)
    result = [0] * n
    for i, digit in enumerate(word):
        wrap, place = divmod(5 * i, n)
        result[place] = -digit if wrap % 2 else digit
    return result


def multiply_matrix(word):
    n = len(word)
    matrix = [[0] * n for _ in range(n)]
    for j in range(n):
        for i, digit in enumerate(word):
            wrap, place = divmod(i + j, n)
            matrix[place][j] = -digit if wrap % 2 else digit
    return fmpz_mat(matrix)


def modular_evaluate(coefficients, root, modulus):
    value = 0
    for digit in reversed(coefficients):
        residue = int(digit.p) * pow(int(digit.q), -1, modulus) % modulus
        value = (value * root + residue) % modulus
    return value


def hensel_root(root, prime, exponent, power, target):
    """Lift X**power=target by simple-root Hensel; target=-1 lifts zeta."""
    modulus = prime
    for _ in range(1, exponent):
        next_modulus = modulus * prime
        error = (pow(root, power, next_modulus) - target) % next_modulus
        assert error % modulus == 0
        derivative = power * pow(root, power - 1, prime) % prime
        root += modulus * (-(error // modulus) * pow(derivative, -1, prime) % prime)
        modulus = next_modulus
    assert pow(root, power, modulus) == target % modulus
    return root


def pair_lattice(root, ratio, modulus, n):
    residues = [pow(root, j, modulus) for j in range(n)]
    residues += [ratio * value % modulus for value in residues]
    inverse = pow(residues[-1], -1, modulus)
    rows = [
        [int(i == j) for j in range(2 * n - 1)] + [-residues[i] * inverse % modulus]
        for i in range(2 * n - 1)
    ]
    rows.append([0] * (2 * n - 1) + [modulus])
    return rows


def integer_kernel(matrix):
    hnf, change = matrix.transpose().hnf(transform=True)
    assert change * matrix.transpose() == hnf and abs(change.det()) == 1
    rank, n = matrix.rank(), matrix.ncols()
    basis = [[int(change[i, j]) for j in range(n)] for i in range(rank, n)]
    assert all(
        matrix * fmpz_mat([word]).transpose() == fmpz_mat(matrix.nrows(), 1)
        for word in basis
    )
    return basis


def native_intersection(basis, prime, root):
    """Impose the original native congruence on a rank-two integer kernel."""
    a, b = basis
    c0, c1 = evaluate(a, root, prime), evaluate(b, root, prime)
    if c1:
        multiplier = -c0 * pow(c1, -1, prime) % prime
        return [[x + multiplier * y for x, y in zip(a, b)], [prime * y for y in b]]
    if c0:
        return [[prime * x for x in a], b]
    return basis


def shortest_binary(basis):
    """Exact Lagrange reduction in the inherited original Euclidean metric."""
    a, b = [list(word) for word in basis]
    while True:
        if energy(b) < energy(a):
            a, b = b, a
        norm = energy(a)
        pairing = sum(x * y for x, y in zip(a, b))
        coefficient = (2 * pairing + norm) // (2 * norm)
        if coefficient == 0:
            assert norm <= energy(b) and 2 * abs(pairing) <= norm
            return a
        b = [y - coefficient * x for x, y in zip(a, b)]


def decode(h_coefficients, n, bound, native_prime, native_root):
    """Promise decoder; no fixture word or seed-derived callable is an input."""
    degree = n // 2
    assert n >= 4 and n & (n - 1) == 0 and degree % 2 == 0
    power = C**degree - 1
    inverse_coefficients = [(-1) ** j * C ** (degree - 1 - j) for j in range(degree)]
    # (X+C)S(X)=L modulo X**D-1, checked by exact integer coefficients.
    product = [0] * degree
    for j, coefficient in enumerate(inverse_coefficients):
        product[j] += C * coefficient
        product[(j + 1) % degree] += coefficient
    assert product == [power] + [0] * (degree - 1)

    primes_tested = []
    for prime in count(2 * n + 1, 2 * n):
        if not fmpz(prime).is_prime():
            continue
        primes_tested.append(prime)
        if power % prime == 0:
            continue
        roots = [r for r in range(1, prime) if pow(r, n, prime) == prime - 1]
        assert len(roots) == n
        try:
            if not all(modular_evaluate(h_coefficients, r, prime) for r in roots):
                continue
        except ValueError:
            continue
        root = roots[0]
        break

    # Dimension2n LLL: lambda1²<=2B via the unknown(-sigma(f),f), and the
    # chosen reduction parameters give first norm²<=2**(2n-1)*lambda1².
    pair_bound = 2 ** (2 * n) * bound
    norm_bound = (2 * n * bound * pair_bound) ** (n // 2)
    precision, modulus = 1, prime
    while modulus <= norm_bound:
        precision += 1
        modulus *= prime
    lifted_root = hensel_root(root, prime, precision, n, -1)
    value = 1
    for j, coefficient in enumerate(inverse_coefficients):
        conjugate_root = pow(lifted_root, pow(5, j, 2 * n), modulus)
        reading = modular_evaluate(h_coefficients, conjugate_root, modulus)
        value = value * pow(reading, coefficient, modulus) % modulus
    residue_roots = [
        r for r in range(1, prime) if pow(r, power, prime) == value % prime
    ]
    assert len(residue_roots) <= prime - 1
    sigma_matrix = [[0] * n for _ in range(n)]
    for j in range(n):
        wrap, place = divmod(5 * j, n)
        sigma_matrix[place][j] = -1 if wrap % 2 else 1
    sigma_matrix = fmpz_mat(sigma_matrix)
    branches, candidates = [], []
    for branch_index, residue_root in enumerate(residue_roots):
        ratio = hensel_root(residue_root, prime, precision, power, value)
        rows = reduce_rows(pair_lattice(lifted_root, ratio, modulus, n), 0.99)
        relation = rows[0]
        branch = {
            "index": branch_index,
            "residue_root": residue_root,
            "pair_squared_norm": energy(relation),
        }
        branches.append(branch)
        if not any(relation) or energy(relation) > pair_bound:
            branch["status"] = "pair_above_bound_or_zero"
            continue
        a, b = relation[:n], relation[n:]
        assert (
            evaluate(a, lifted_root, modulus)
            + ratio * evaluate(b, lifted_root, modulus)
        ) % modulus == 0
        operator = multiply_matrix(a) + multiply_matrix(b) * sigma_matrix
        basis = integer_kernel(operator)
        branch["kernel_dimension"] = len(basis)
        if len(basis) != 2:
            branch["status"] = (
                "zero_kernel" if not basis else "unexpected_kernel_dimension"
            )
            continue
        original_basis = native_intersection(basis, native_prime, native_root)
        answer = shortest_binary(original_basis)
        branch["native_squared_norm"] = energy(answer)
        assert any(answer) and evaluate(answer, native_root, native_prime) == 0
        if energy(answer) > bound:
            branch["status"] = "outside_native_cap"
            continue
        branch["status"] = "verified_native_word"
        candidates.append({"branch": branch_index, "word": answer, "a": a, "b": b})
    return candidates, {
        "C": C,
        "L": power,
        "L_bits": power.bit_length(),
        "inverse_exponents_bits": max(
            abs(v).bit_length() for v in inverse_coefficients
        ),
        "split_primes_tested": primes_tested,
        "split_prime": prime,
        "residue_root": root,
        "L_roots_mod_prime": len(residue_roots),
        "maximum_L_roots_mod_prime": gcd(power, prime - 1),
        "precision": precision,
        "modulus_bits": modulus.bit_length(),
        "modulus_exceeds_norm_bound": modulus > norm_bound,
        "pair_squared_norm_bound": pair_bound,
        "branches": branches,
        "branch_status_counts": dict(Counter(branch["status"] for branch in branches)),
        "accepted_native_candidates": len(candidates),
    }


def explicit_seeded_reading(word):
    """Expand the actual field reading; only its rational coefficients leave."""
    n = len(word)
    x = fmpq_poly([0, 1])
    modulus = x**n + 1
    f, sf, ssf = map(fmpq_poly, (word, sigma(word), sigma(sigma(word))))
    divisor, inverse_f, _ = f.xgcd(modulus)
    assert divisor == 1
    h = ssf * (sf ** (C - 1) % modulus) * (inverse_f**C % modulus) % modulus
    return [h[j] for j in range(n)], h


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--n16", action="store_true", help="run the optional degree16 fixture"
    )
    args = parser.parse_args()
    started = perf_counter()
    n, native_prime, native_root = (16, 97, 19) if args.n16 else (8, 17, 3)
    source_rows = reduce_rows(native_basis(n, native_prime, native_root), 0.99)
    seed = min(source_rows, key=energy)
    bound = energy(seed)
    coefficients, h = explicit_seeded_reading(seed)
    candidates, report = decode(coefficients, n, bound, native_prime, native_root)

    # Independent checks outside the decoder, after it returns its native word.
    matches = []
    for candidate in candidates:
        _, recovered_reading = explicit_seeded_reading(candidate["word"])
        match = recovered_reading == h
        report["branches"][candidate["branch"]]["exact_reading_match_in_harness"] = (
            match
        )
        if match:
            matches.append(candidate)
    assert matches, "no branch inverted the explicit source reading"
    selected = min(matches, key=lambda candidate: energy(candidate["word"]))
    answer = selected["word"]
    source_root = (
        evaluate(sigma(seed), report["residue_root"], report["split_prime"])
        * pow(
            evaluate(seed, report["residue_root"], report["split_prime"]),
            -1,
            report["split_prime"],
        )
        % report["split_prime"]
    )
    for branch in report["branches"]:
        branch["matches_source_root_in_harness"] = branch["residue_root"] == source_root
    zero = fmpz_mat(n, 1)
    assert (
        multiply_matrix(selected["a"]) * fmpz_mat([seed]).transpose()
        + multiply_matrix(selected["b"]) * fmpz_mat([sigma(seed)]).transpose()
    ) == zero
    minimum, counts, _ = first_shell(n, native_prime, native_root)
    assert minimum == bound == energy(answer) == 3
    # Below the source energy there is no inversion promise. This separately
    # exercises the sound physical-cap rejection, using the proved native NO.
    below_cap, below_report = decode(
        coefficients, n, bound - 1, native_prime, native_root
    )
    assert not below_cap and below_report["branch_status_counts"].get(
        "outside_native_cap", 0
    )
    gaussian_orbit = {tuple(seed)}
    v = list(seed)
    for _ in range(3):
        v = [-digit for digit in v[n // 2 :]] + v[: n // 2]
        gaussian_orbit.add(tuple(v))
    assert tuple(answer) in gaussian_orbit
    report.update(
        {
            "status": "PASS",
            "source": "SEEDED explicit reading from a native LLL word",
            "decoder_inputs": ["rational h coefficients", "n", "B", "native P"],
            "n": n,
            "B": bound,
            "native_prime": native_prime,
            "native_root": native_root,
            "h_numerator": [int(v) for v in h.numer()],
            "h_denominator": int(h.denom()),
            "seed": seed,
            "answer": answer,
            "answer_energy": energy(answer),
            "selected_branch": selected["branch"],
            "a": selected["a"],
            "b": selected["b"],
            "exact_matching_output_branches": len(matches),
            "branches_without_exact_matching_output": len(report["branches"])
            - len(matches),
            "best_verified_native_energy": min(
                energy(candidate["word"]) for candidate in candidates
            ),
            "lower_cap_rejection_status_counts": below_report["branch_status_counts"],
            "independent_pinned_shell_counts": counts,
            "exact_relation_rechecked_outside_decoder": True,
            "exact_reading_rechecked_outside_decoder": True,
            "seconds": round(perf_counter() - started, 3),
        }
    )
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
