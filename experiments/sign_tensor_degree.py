"""Exact native sign-tensor multiplier-degree audit; Python standard library.

Run: python3 experiments/sign_tensor_degree.py

The seven unit magnitudes are intentionally supplied. Exhaustive signs
identify the true pair relations; this audits their algebraic recovery,
not acquisition of a support or a polynomial-time sign solver.

Work in F_p[e_0,...,e_(s-1)]/(e_i^2-1). At the two zeros of L, h/L has
two arbitrary function values. Walsh inversion characterizes every
multiplier, so high-degree coefficient rank tests give the EXACT minimum
reduced degree. Independent coefficient-space Macaulay tests agree.
"""

import json
from itertools import combinations
from math import isqrt
from time import perf_counter

N, P, OMEGA = 8, 881, 767
SITES = (0, 1, 2, 3, 4, 6, 7)


def sign(vertex, bit):
    return -1 if vertex >> bit & 1 else 1


def character(mask, vertex):
    return -1 if (mask & vertex).bit_count() % 2 else 1


def walsh(values, p, normalize=False):
    """Exact Walsh transform, indexed by subsets/negative-sign masks."""
    out = [x % p for x in values]
    width = 1
    while width < len(out):
        for start in range(0, len(out), 2 * width):
            for j in range(start, start + width):
                a, b = out[j], out[j + width]
                out[j], out[j + width] = (a + b) % p, (a - b) % p
        width *= 2
    if normalize:
        inv = pow(len(out), -1, p)
        out = [x * inv % p for x in out]
    return out


def reduced(vector, basis, p):
    row = list(vector)
    for pivot, old in sorted(basis.items()):
        if row[pivot]:
            factor = row[pivot]
            row = [(a - factor * b) % p for a, b in zip(row, old)]
    return row


def insert(vector, basis, p):
    row = reduced(vector, basis, p)
    pivot = next((j for j, x in enumerate(row) if x), None)
    if pivot is not None:
        inv = pow(row[pivot], -1, p)
        basis[pivot] = tuple(x * inv % p for x in row)
    return pivot is not None


def rank(rows, p):
    basis = {}
    for row in rows:
        insert(row, basis, p)
    return len(basis)


def multiply_linear(coefficients, weights, p):
    out = [0] * len(coefficients)
    for mask, c in enumerate(coefficients):
        if c:
            for i, b in enumerate(weights):
                target = mask ^ (1 << i)
                out[target] = (out[target] + b * c) % p
    return out


def macaulay_layers(weights, p):
    """Images of all degree-at-most-d reduced monomials under L."""
    s, basis, layers = len(weights), {}, []
    for degree in range(s + 1):
        for mask in range(1 << s):
            if mask.bit_count() != degree:
                continue
            column = [0] * (1 << s)
            for i, b in enumerate(weights):
                column[mask ^ (1 << i)] = b
            insert(column, basis, p)
        layers.append(dict(basis))
    return layers


def free_value_table(coefficients, zero_vertices, p):
    """Two free values at the zeros are the ENTIRE multiplier freedom."""
    size = len(coefficients)
    s = size.bit_length() - 1
    inv = pow(size, -1, p)
    table = []
    for degree in range(s + 1):
        rows, augmented = [], []
        for mask, c in enumerate(coefficients):
            if mask.bit_count() > degree:
                row = [character(mask, z) * inv % p for z in zero_vertices]
                rows.append(row)
                augmented.append(row + [-c % p])
        coefficient_rank, augmented_rank = rank(rows, p), rank(augmented, p)
        table.append(
            {
                "degree": degree,
                "high_degree_constraints": len(rows),
                "coefficient_rank": coefficient_rank,
                "augmented_rank": augmented_rank,
                "feasible": coefficient_rank == augmented_rank,
            }
        )
    return table


def generic_top_layer_ranks(s, p):
    """Weights conjugate the top-degree map to square-free multiplication.

    Its injectivity below s/2 forces the highest multiplier layer to
    vanish. Constants cannot yield this target (it is not proportional
    to L), giving the generic lower bound ceil(s/2) in this fixture.
    """
    records = []
    for degree in range((s + 1) // 2):
        source = [m for m in range(1 << s) if m.bit_count() == degree]
        target = [m for m in range(1 << s) if m.bit_count() == degree + 1]
        columns = [[int((t & mask) == mask) for t in target] for mask in source]
        actual_rank = rank(columns, p)
        assert actual_rank == len(source)
        records.append([degree, len(source), actual_rank])
    return records


def independent_native_ball(n, p, omega, bound):
    """All integer words, including doubled digits; no sign-profile input."""
    weights = [pow(omega, i, p) for i in range(n)]
    counts, native_counts = [0] * (bound + 1), [0] * (bound + 1)
    hits = set()

    def visit(index, energy, residue, word):
        if index == n:
            counts[energy] += 1
            if energy and not residue % p:
                native_counts[energy] += 1
                hits.add(tuple(word))
            return
        radius = isqrt(bound - energy)
        for digit in range(-radius, radius + 1):
            visit(
                index + 1,
                energy + digit * digit,
                residue + digit * weights[index],
                word + [digit],
            )

    visit(0, 0, 0, [])
    return counts, native_counts, hits


def main():
    start = perf_counter()
    s, p = len(SITES), P
    assert p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))
    assert pow(OMEGA, N, p) == p - 1
    weights = [pow(OMEGA, i, p) for i in SITES]
    linear_values = [
        sum(b * sign(vertex, i) for i, b in enumerate(weights)) % p
        for vertex in range(1 << s)
    ]
    zeros = [v for v, value in enumerate(linear_values) if not value]
    assert len(zeros) == 2 and zeros[0] ^ zeros[1] == (1 << s) - 1
    left_size = 1 << (s // 2)
    # The low bits select the left signs and the high bits select the right.
    grid = [linear_values[j::left_size] for j in range(left_size)]
    power_ranks = [
        rank([[pow(value, degree, p) for value in row] for row in grid], p)
        for degree in range(left_size)
    ]
    reciprocal_rank = rank(
        [[pow(1 + value, -1, p) for value in row] for row in grid], p
    )
    indicator_rank = rank([[int(value == 0) for value in row] for row in grid], p)
    assert power_ranks == list(range(1, left_size + 1))
    assert reciprocal_rank == left_size and indicator_rank == 2
    true_vertex = next(v for v in zeros if sign(v, 0) == 1)
    true_signs = [sign(true_vertex, i) for i in range(s)]
    layers = macaulay_layers(weights, p)
    nonlinear_rows = [m for m in range(1 << s) if m.bit_count() != 1]
    linear_consequence_dimensions = [
        len(basis)
        - rank([[column[j] for j in nonlinear_rows] for column in basis.values()], p)
        for basis in layers
    ]
    # Below degree six, even arbitrary linear combinations give only L.
    assert linear_consequence_dimensions == [1, 1, 1, 1, 1, 1, 6, 6]
    degrees, first_certificate = [], None
    for i, j in combinations(range(s), 2):
        h = [0] * (1 << s)
        h[1 << i], h[1 << j] = true_signs[j] % p, -true_signs[i] % p
        h_values = [
            true_signs[j] * sign(v, i) - true_signs[i] * sign(v, j)
            for v in range(1 << s)
        ]
        assert all(h_values[z] == 0 for z in zeros)
        multiplier_values = [
            value * pow(l, -1, p) % p if l else 0
            for value, l in zip(h_values, linear_values)
        ]
        coefficients = walsh(multiplier_values, p, normalize=True)
        assert walsh(coefficients, p) == multiplier_values
        assert multiply_linear(coefficients, weights, p) == h
        table = free_value_table(coefficients, zeros, p)
        degree = next(row["degree"] for row in table if row["feasible"])
        direct_degree = next(
            d for d, basis in enumerate(layers) if not any(reduced(h, basis, p))
        )
        assert degree == direct_degree == 6
        degrees.append(degree)
        if first_certificate is None:
            # Two incompatible requirements on the sum of the free values
            # already exclude degree <=5 for the first true pair relation.
            required = []
            for mask, c in enumerate(coefficients):
                if mask.bit_count() == 6:
                    value = -c * (1 << s) * character(mask, true_vertex) % p
                    required.append([mask, c, value])
            assert len({row[2] for row in required}) > 1
            first_certificate = {
                "pair_indices": [i, j],
                "free_value_rank_table": table,
                "degree_six_coefficients_and_required_free_sum": required,
                "nonzero_multiplier_terms": sum(bool(c) for c in coefficients),
            }
    generic_ranks = generic_top_layer_ranks(s, p)
    generic_lower = (s + 1) // 2
    assert min(degrees) > generic_lower
    counts, native_counts, native_words = independent_native_ball(N, p, OMEGA, s)
    word = [0] * N
    for i, value in zip(SITES, true_signs):
        word[i] = value
    orbit, current = set(), word
    for _ in range(2 * N):
        orbit.add(tuple(current))
        current = [-current[-1]] + current[:-1]
    assert native_words == orbit and not any(native_counts[1:s])
    assert sum(counts) == 12369 and native_counts[s] == 16
    report = {
        "native_input": [N, p, OMEGA],
        "supplied_unit_sites": SITES,
        "linear_weights": weights,
        "true_signs_with_first_positive": true_signs,
        "sign_vertices_checked": 1 << s,
        "zero_vertices": zeros,
        "balanced_matrix_power_ranks": power_ranks,
        "balanced_matrix_reciprocal_rank": reciprocal_rank,
        "balanced_matrix_zero_indicator_rank": indicator_rank,
        "pair_relations_checked": len(degrees),
        "exact_minimum_multiplier_degrees": sorted(set(degrees)),
        "generic_symbolic_lower_bound": generic_lower,
        "generic_top_layer_ranks_degree_columns_rank": generic_ranks,
        "macaulay_ranks_by_degree": [len(basis) for basis in layers],
        "linear_consequence_dimensions_by_degree": linear_consequence_dimensions,
        "first_pair_certificate": first_certificate,
        "independent_integer_ball_counts_by_energy": counts,
        "native_counts_by_energy": native_counts,
        "minimum": s,
        "seconds": perf_counter() - start,
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
