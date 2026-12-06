"""Recover a shortest native word from scalar replies along a finite-field curve.

Run python3 experiments/curve_scalar_readout.py. The list decoder takes only
the q scalars, q, and the word dimension. It constructs a vanishing bivariate
interpolant and extracts all sufficiently agreeing degree-bounded polynomials.
The physical shell is enumerated only after decoding, for an independent audit.
"""

import json
from collections import Counter
from math import comb
from random import Random

from perturbed_carry_readout import centered, dot, exact_shell, scalar_carry


def monomial_rectangle(q, dimension):
    # More coefficients than observations. We minimize the maximum degree
    # after substituting a hidden polynomial of degree at most dimension.
    _, x_bound, y_bound = min(
        (q // (b + 1) + dimension * b, q // (b + 1), b) for b in range(1, q)
    )
    assert (x_bound + 1) * (y_bound + 1) > q
    return x_bound, y_bound


def interpolant(values, q, dimension):
    a, b = monomial_rectangle(q, dimension)
    monomials = sorted(
        ((i, j) for i in range(a + 1) for j in range(b + 1)),
        key=lambda powers: (powers[0] + dimension * powers[1], powers[1]),
    )
    powers_x = [[pow(x, i, q) for x in range(q)] for i in range(a + 1)]
    powers_y = [[pow(y, j, q) for y in values] for j in range(b + 1)]
    pivots = {}
    reductions = 0
    for column, (i, j) in enumerate(monomials):
        samples = [x * y % q for x, y in zip(powers_x[i], powers_y[j])]
        coefficients = [0] * column + [1]
        # Each normalized pivot includes its expression in original columns.
        # Express the first dependency as a nonzero polynomial relation.
        for row_index in range(q):
            factor = samples[row_index]
            if not factor:
                continue
            if row_index not in pivots:
                inverse = pow(factor, -1, q)
                pivots[row_index] = (
                    [x * inverse % q for x in samples[row_index:]],
                    [x * inverse % q for x in coefficients],
                )
                break
            basis_values, basis_coefficients = pivots[row_index]
            reductions += 1
            for k, val in enumerate(basis_values, row_index):
                samples[k] = (samples[k] - factor * val) % q
            for k, coef in enumerate(basis_coefficients):
                coefficients[k] = (coefficients[k] - factor * coef) % q
        else:
            poly = {key: c for key, c in zip(monomials, coefficients) if c}
            assert poly
            assert all(
                sum(c * powers_x[i][t] * powers_y[j][t] for (i, j), c in poly.items())
                % q
                == 0
                for t in range(q)
            )
            return poly, {
                "rectangular_x_bound": a,
                "rectangular_y_bound": b,
                "worst_weighted_degree": a + dimension * b,
                "actual_weighted_degree": max(i + dimension * j for i, j in poly),
                "nonzero_monomials": len(poly),
                "columns_examined": column + 1,
                "modular_column_eliminations": reductions,
            }
    raise AssertionError("an underdetermined interpolation system must have a relation")


def strip_x(poly):
    order = min(i for i, _ in poly)
    return {(i - order, j): val for (i, j), val in poly.items()}


def extend_prefix(poly, digit, q):
    # Substitute Y=digit+XY and divide the maximum common power of X.
    expanded = Counter()
    for (i, j), val in poly.items():
        for h in range(j + 1):
            expanded[i + h, h] += val * comb(j, h) * pow(digit, j - h, q)
    result = {key: val % q for key, val in expanded.items() if val % q}
    assert result
    return strip_x(result)


def extract_roots(poly, q, dimension):
    """Build coefficient prefixes over F_q, including the unknown intercept."""
    frontier = [((), strip_x(poly))]
    widths = []
    root_tests = 0
    for _ in range(dimension + 1):
        updated = []
        for prefix, residual in frontier:
            row = {j: c for (i, j), c in residual.items() if i == 0}
            assert row
            for digit in range(q):
                root_tests += 1
                if sum(v * pow(digit, j, q) for j, v in row.items()) % q == 0:
                    updated.append(
                        (prefix + (digit,), extend_prefix(residual, digit, q))
                    )
        frontier = updated
        widths.append(len(frontier))
    roots = [
        prefix for prefix, residual in frontier if not any(j == 0 for _, j in residual)
    ]
    return roots, {"prefix_widths": widths, "field_root_tests": root_tests}


def list_decode(values, q, dimension):
    assert len(values) == q
    poly, interpolation_work = interpolant(values, q, dimension)
    roots, extraction_work = extract_roots(poly, q, dimension)
    required = interpolation_work["actual_weighted_degree"] + 1
    decoded = []
    for coefficients in roots:
        agreements = sum(
            sum(c * pow(x, j, q) for j, c in enumerate(coefficients)) % q == y
            for x, y in enumerate(values)
        )
        if agreements >= required:
            decoded.append((coefficients, agreements))
    return decoded, {
        **interpolation_work,
        **extraction_work,
        "formal_roots": len(roots),
        "candidates_above_actual_degree": len(decoded),
    }


def replay(q, alternate_representatives):
    n, p, omega = 4, 41, 3
    # omega-X is native and bounds the size of the unknown first shell.
    bound = omega**2 + 1
    weights = tuple(centered(pow(omega, i, p), p) for i in range(n))
    gate_modulus = 7
    rng = Random(0)
    tau = tuple(rng.randint(1, 128) for _ in range(n))
    separation = 2 * bound * (q + 1) + 1
    base = tuple(separation * t for t in tau)
    offsets = []
    rows = []
    all_tags = []
    for x in range(q):
        u = tuple(pow(x, i, q) for i in range(1, n + 1))
        row = list(weights)
        if alternate_representatives and x % 2:
            # Both integer rows implement the same native residue test. Their
            # genuine scalar carries differ by the unknown first coefficient.
            row[0] += p
        tags = tuple(b + s for b, s in zip(base, u))
        offsets.append(u)
        rows.append(tuple(row))
        all_tags.append(tags)

    stages = []
    for grade in range(1, bound + 1):
        reports = []
        work = 0
        peak = 0
        for row, tags in zip(rows, all_tags):
            report, steps, width = scalar_carry(row, p, grade, tags, gate_modulus)
            reports.append(report)
            work += steps
            peak = max(peak, width)
        decoded, decoding_work = list_decode([r % q for r in reports], q, n)
        verified = []
        for coefficients, count in decoded:
            word = tuple(centered(x, q) for x in coefficients[1:])
            if dot(word, word) == grade and dot(weights, word) % p == 0:
                verified.append(
                    {"intercept": coefficients[0], "word": word, "agreements": count}
                )
        stages.append(
            {
                "grade": grade,
                "queries": q,
                "scalar_dp_transitions": work,
                "decoded_native_polynomials": len(verified),
            }
        )
        if verified:
            break
    else:
        raise AssertionError("no native word was found at the input bound")

    # Independent diagnostics. Neither the word nor its intercepts enter the
    # finite-field list decoder or the scalar queries above.
    native = exact_shell(weights, p, grade)
    assert all(not exact_shell(weights, p, e) for e in range(1, grade))
    winner = min(native, key=lambda word: dot(tau, word))
    assert all(dot(tau, x) > dot(tau, winner) for x in native if x != winner)
    exact_by_constant = Counter()
    opportunities = Counter()
    margin = None
    for report, u, row in zip(reports, offsets, rows):
        const = dot(base, winner) + dot(row, winner) // p
        opportunities[const % q] += 1
        exact_by_constant[const % q] += report == const + dot(u, winner)
        for x in native:
            if x != winner:
                gap = (
                    dot(row, x) // p + dot(base, x) + dot(u, x) - const - dot(u, winner)
                )
                margin = gap if margin is None else min(margin, gap)
    assert margin > 0 and all(
        v > decoding_work["worst_weighted_degree"] for v in exact_by_constant.values()
    )
    recovered_constants = {
        record["intercept"] for record in verified if record["word"] == winner
    }
    assert set(exact_by_constant) == recovered_constants
    return {
        "n": n,
        "p": p,
        "omega": omega,
        "grade": grade,
        "q": q,
        "tau": tau,
        "base_stride": separation,
        "gate_modulus": gate_modulus,
        "alternate_native_raw_representatives": alternate_representatives,
        "number_of_raw_constants": len(opportunities),
        "correct_integer_replies_per_constant": dict(exact_by_constant),
        "first_shell_curve_queries": q,
        "total_curve_queries": sum(stage["queries"] for stage in stages),
        "total_scalar_dp_transitions": sum(
            stage["scalar_dp_transitions"] for stage in stages
        ),
        "energy_scan": stages,
        "scalar_dp_transitions": work,
        "peak_scalar_states": peak,
        "list_decoder": decoding_work,
        "verified_polynomials": verified,
        "stable_native_winner": winner,
        "smallest_curve_margin": margin,
        "independent_shell_size": len(native),
    }


if __name__ == "__main__":
    print(
        json.dumps(
            {"one_raw_row": replay(257, False), "two_raw_rows": replay(1021, True)},
            indent=2,
        )
    )
