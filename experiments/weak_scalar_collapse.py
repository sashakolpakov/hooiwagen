"""Certified exact SVP through weak scalar edges in a free coefficient basis.

Every edge uses the actual integral even/odd permutation, equal child Grams,
and an exact rational PSD certificate for [[A,2C],[2C^t,A]]. The leaf uses
deterministic exact Gram-LLL followed by complete exact sphere enumeration.
No PARI process, shortest-vector oracle, floating point or period enumeration
is used. A strong edge returns STRONG_EDGE, never a negative SVP decision.

This implements a certified restricted family, not a universal normalization
or a solver for arbitrary nonfree module presentations.
"""
from fractions import Fraction as Q
from math import prod
from pathlib import Path
import hashlib
import json
import time

from deterministic_gram_lll import lll_basis
from exact_svp import (NodeLimit, energy, enumerate_minimum, ldl, matmul,
                       matrix_vector, transpose)
from sunit_probe import determinant


def standard_action(n, r):
    d = n * r
    return tuple(tuple(((-1 if j % n == n - 1 else 1)
                         if i == (j // n) * n + (j % n + 1) % n else 0)
                        for j in range(d)) for i in range(d))


def invariant(g, n, r):
    destination = tuple((j // n) * n + (j % n + 1) % n for j in range(n * r))
    signs = tuple(-1 if j % n == n - 1 else 1 for j in range(n * r))
    return all(signs[i] * signs[j] * g[destination[i]][destination[j]] == g[i][j]
               for i in range(n * r) for j in range(n * r))


def psd_certificate(g):
    """Exact LDL identity, or an exact rational vector of negative energy."""
    d = len(g)
    if any(len(row) != d for row in g) or g != transpose(g):
        raise ValueError("PSD input must be symmetric and square")
    work = [list(map(Q, row)) for row in g]
    lower = [[Q(i == j) for j in range(d)] for i in range(d)]
    diagonal = []

    def negative_witness(k, tail):
        v = [Q(0)] * d
        for i, value in tail.items():
            v[i] = value
        for i in range(k - 1, -1, -1):
            v[i] = -sum(lower[j][i] * v[j] for j in range(i + 1, d))
        value = energy(g, v)
        assert value < 0
        return {"ok": False, "failed_pivot": k,
                "negative_vector": tuple(v), "negative_energy": value}

    for k in range(d):
        pivot = work[k][k]
        if pivot < 0:
            return negative_witness(k, {k: Q(1)})
        if pivot == 0:
            j = next((j for j in range(k + 1, d) if work[k][j]), None)
            if j is not None:
                return negative_witness(k, {k: -(work[j][j] + 1) / (2 * work[k][j]), j: Q(1)})
            diagonal.append(Q(0))
            continue
        diagonal.append(pivot)
        for i in range(k + 1, d):
            lower[i][k] = work[i][k] / pivot
        for i in range(k + 1, d):
            for j in range(k + 1, d):
                work[i][j] -= lower[i][k] * pivot * lower[j][k]
    # Replay the complete Gram identity, including every zero-pivot row.
    assert all(sum(lower[i][k] * diagonal[k] * lower[j][k] for k in range(d)) == g[i][j]
               for i in range(d) for j in range(d))
    assert all(x >= 0 for x in diagonal)
    return {"ok": True, "diagonal": tuple(diagonal),
            "zero_pivots": sum(x == 0 for x in diagonal), "gram_identity_verified": True}


def leaf_svp(g, node_limit=None):
    """Exact fixed-rank leaf with an explicit height-independent node bound.

    In a delta=3/4, size-reduced LLL basis, d_i>=2^-i*d_0. Searching
    below ||b_0||^2=d_0 has at most 2*2^ceil(i/2)+1 choices at level i.
    Thus (r+1)*product_i(2*2^ceil(i/2)+1) bounds all enumeration nodes.
    The guard reports RESOURCE_LIMIT rather than a false negative.
    """
    r = len(g)
    u = lll_basis(g)
    h = matmul(transpose(u), matmul(g, u))
    _, diagonal = ldl(h)
    assert h[0][0] == diagonal[0]
    assert all((2 ** i) * diagonal[i] >= diagonal[0] for i in range(r))
    theoretical_nodes = (r + 1) * prod(2 * (1 << ((i + 1) // 2)) + 1 for i in range(r))
    budget = theoretical_nodes if node_limit is None else min(node_limit, theoretical_nodes)
    try:
        minimum, minima, nodes = enumerate_minimum(h, h[0][0], node_limit=budget)
    except NodeLimit as failure:
        return {"status": "RESOURCE_LIMIT", "reason": str(failure),
                "theoretical_node_bound": theoretical_nodes, "used_budget": budget}
    vector = matrix_vector(u, min(minima))
    assert any(vector) and energy(g, vector) == minimum
    return {"status": "SOLVED", "minimum": minimum, "vector": vector,
            "leaf_rank": r, "enumeration_nodes": nodes,
            "theoretical_node_bound": theoretical_nodes,
            "unimodular_lll_basis": u, "reduced_gram": h,
            "exact_enumeration_completed": True}


def weak_scalar_svp(g, n, r, leaf_node_limit=None, leaf_degree=1):
    """Solve when ALL canonical scalar edges certify; else return a boundary.

    Coefficient order is block*n+exponent for each of r free R_n blocks.
    No implicit nonintegral coordinate change or replacement of ring rank
    by ambient rank is permitted. The actual field rank stays r throughout.
    ``leaf_degree`` may be any power of two dividing n. The exact leaf solver
    then handles ordinary dimension r*leaf_degree, allowing strong bottom
    edges while retaining the certified weak upper hierarchy.
    """
    if n < 1 or n & (n - 1) or r < 1:
        raise ValueError("n must be a positive power of two and r positive")
    if leaf_degree < 1 or leaf_degree & (leaf_degree - 1) or n % leaf_degree:
        raise ValueError("leaf_degree must be a positive power of two dividing n")
    if len(g) != n * r or any(len(row) != n * r for row in g):
        raise ValueError("Gram dimensions must equal n*r")
    if any(Q(x).denominator != 1 for row in g for x in row):
        raise ValueError("this wrapper requires an integral Gram")
    g = tuple(tuple(int(x) for x in row) for row in g)
    if g != transpose(g):
        raise ValueError("Gram must be symmetric")
    ldl(g)
    if not invariant(g, n, r):
        return {"status": "UNSUPPORTED_INPUT", "reason": "not invariant under the supplied standard scalar action"}
    if n == leaf_degree:
        answer = leaf_svp(g, leaf_node_limit)
        answer.update({"leaf_degree": leaf_degree, "ring_rank": r,
                       "leaf_ordinary_rank": n * r})
        return answer
    m = n // 2
    even = tuple(block * n + 2 * i for block in range(r) for i in range(m))
    odd = tuple(i + 1 for i in even)
    block = lambda rows, cols: tuple(tuple(g[i][j] for j in cols) for i in rows)
    a, c, d = block(even, even), block(even, odd), block(odd, odd)
    if a != d:
        return {"status": "UNSUPPORTED_INPUT", "reason": "actual even and odd child Grams differ"}
    # Verify the ACTUAL scalar relation J(a,b)=(T b,a) on every basis vector.
    j, t = standard_action(n, r), standard_action(m, r)
    ordered = even + odd
    split_j = tuple(tuple(j[i][h] for h in ordered) for i in ordered)
    size = m * r
    expected_j = tuple(tuple((t[i][h - size] if i < size <= h else
                              int(i - size == h) if h < size <= i else 0)
                             for h in range(2 * size)) for i in range(2 * size))
    assert split_j == expected_j
    weak = tuple(tuple((a[i][h] if i < size and h < size else
                         a[i - size][h - size] if i >= size and h >= size else
                         2 * c[i][h - size] if i < size else 2 * c[h][i - size])
                        for h in range(2 * size)) for i in range(2 * size))
    certificate = psd_certificate(weak)
    edge = {"degree": n, "child_degree": m, "ring_rank": r,
            "actual_integer_even_odd_split_verified": True,
            "equal_child_grams_verified": True, "scalar_action_identity_verified": True,
            "weak_certificate": certificate,
            "nonzero_cross_entries": sum(x != 0 for row in c for x in row)}
    if not certificate["ok"]:
        return {"status": "STRONG_EDGE", "degree": n, "ring_rank": r,
                "edge": edge, "meaning": "weak-collapse certificate rejected; no negative SVP conclusion"}
    child = weak_scalar_svp(a, m, r, leaf_node_limit, leaf_degree)
    if child["status"] != "SOLVED":
        return {"status": child["status"], "edge": edge, "child": child}
    vector = [0] * (n * r)
    for i, z in zip(even, child["vector"]):
        vector[i] = z
    vector = tuple(vector)
    assert any(vector) and energy(g, vector) == child["minimum"]
    return {"status": "SOLVED", "minimum": child["minimum"], "vector": vector,
            "degree": n, "ring_rank": r, "edge": edge, "child": child,
            "energy_recovery_verified": True}


def negacyclic_product(a, b):
    n = len(a)
    result = [0] * n
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    result[(i + j) % n] += (-1 if i + j >= n else 1) * x * y
    return tuple(result)


def dense_product_family(n):
    """alpha=product_{j<log2(n)}(4+X^(2^j)+X^(-2^j))."""
    if n < 2 or n & (n - 1):
        raise ValueError("family degree must be a power of two at least2")
    alpha = (1,) + (0,) * (n - 1)
    step = 1
    while step < n:
        factor = [0] * n
        factor[0] += 4
        factor[step] += 1
        factor[n - step] -= 1
        alpha = negacyclic_product(alpha, factor)
        step *= 2
    columns = [alpha]
    for _ in range(n - 1):
        v = columns[-1]
        columns.append((-v[-1],) + v[:-1])
    gram = tuple(tuple(columns[j][i] for j in range(n)) for i in range(n))
    assert gram == transpose(gram) and gram[0][0] == n * n
    assert all((gram[0][j] == 0) == (j == n // 2) for j in range(1, n))
    return gram


def weak_extension(f):
    """One actual free scalar extension with A=4F,C=F(I+T)."""
    m = len(f)
    t = standard_action(m, 1)
    one_plus_t = tuple(tuple(int(i == j) + t[i][j] for j in range(m)) for i in range(m))
    c = matmul(f, one_plus_t)
    a = tuple(tuple(4 * x for x in row) for row in f)
    parent = tuple(tuple((a[i // 2][j // 2] if i % 2 == j % 2 else
                          c[i // 2][j // 2] if i % 2 == 0 else c[j // 2][i // 2])
                         for j in range(2 * m)) for i in range(2 * m))
    assert invariant(parent, 2 * m, 1)
    return parent


def family_period_certificate(g):
    """An explicit basis of Gamma={z:(I+T)z in4Z^m}, index2^(2m-1)."""
    n, m = len(g), len(g) // 2
    assert n >= 4
    a = tuple(tuple(g[2 * i][2 * j] for j in range(m)) for i in range(m))
    c = tuple(tuple(g[2 * i][2 * j + 1] for j in range(m)) for i in range(m))
    t = standard_action(m, 1)
    one_plus_t = tuple(tuple(int(i == j) + t[i][j] for j in range(m)) for i in range(m))
    assert matmul(a, one_plus_t) == tuple(tuple(4 * x for x in row) for row in c)
    h = tuple(tuple(2 * ((-1) ** i) if j == 0 else 4 * int(i == j)
                    for j in range(m)) for i in range(m))
    index = abs(determinant(h))
    assert index == 2 ** (2 * m - 1)
    assert all(x % 4 == 0 for row in matmul(one_plus_t, h) for x in row)
    assert tuple(Q(x, 4) for x in matrix_vector(one_plus_t, tuple(row[0] for row in h))) == (
        Q(1),) + (Q(0),) * (m - 1)
    # Coordinate recurrence z_i=-z_(i-1) mod4 and2*z_0=0 mod4 proves
    # this is the ENTIRE period lattice, rather than a sublattice certificate.
    assert m % 2 == 0 and abs(determinant(one_plus_t)) == 2
    return {"child_degree": m, "period_index": index, "period_index_bits": index.bit_length(),
            "fixed_parity_response_exact_period_index": 4 ** m,
            "fixed_parity_period_is_4Z_power_m_from_zero_sets": True,
            "P_equals_I_plus_T_over_4_verified": True,
            "integer_period_basis_determinant_verified": True,
            "full_period_lattice_from_coordinate_recurrence": True}


def jsonable(value):
    if isinstance(value, Q):
        return [value.numerator, value.denominator]
    if isinstance(value, dict):
        return {k: jsonable(v) for k, v in value.items()}
    if isinstance(value, (tuple, list)):
        return [jsonable(v) for v in value]
    return value


def main():
    started = time.monotonic()
    families = []
    for n in (4, 8, 16, 32, 64):
        g = dense_product_family(n)
        answer = weak_scalar_svp(g, n, 1)
        assert answer["status"] == "SOLVED" and answer["minimum"] == n * n
        connected = {0}
        while True:
            enlarged = connected | {j for i in connected for j in range(n) if i != j and g[i][j]}
            if enlarged == connected:
                break
            connected = enlarged
        assert len(connected) == n
        families.append({"degree": n, "ring_rank": 1, "minimum": answer["minimum"],
                         "dense_off_diagonal_entries": n * (n - 2),
                         "ordinary_indecomposability_from_connected_minimum_basis_graph": True,
                         "period": family_period_certificate(g), "solution": answer})

    # Genuine endpoint: n=2,r=2, A=2I, C=[[0,1],[-1,0]]. The doubled
    # weak certificate is PSD with zero pivots; mixed-half minimizers exist.
    endpoint = ((2, 0, 0, 1), (0, 2, -1, 0),
                (0, -1, 2, 0), (1, 0, 0, 2))
    endpoint_answer = weak_scalar_svp(endpoint, 2, 2)
    assert endpoint_answer["status"] == "SOLVED" and endpoint_answer["minimum"] == 2
    assert endpoint_answer["edge"]["weak_certificate"]["zero_pivots"] == 2
    assert energy(endpoint, (1, 0, 0, -1)) == 2

    # Large integer module shear: actual coefficient action is preserved,
    # and exact leaf LLL removes the height before complete enumeration.
    shear_size = 10 ** 100 + 7
    shear = ((1, shear_size, -shear_size ** 2), (0, 1, shear_size), (0, 0, 1))
    base = ((3, 0, 0), (0, 5, 0), (0, 0, 7))
    leaf = matmul(transpose(shear), matmul(base, shear))
    n, r = 8, 3
    dense_factor = dense_product_family(n)
    sheared = tuple(tuple(leaf[i // n][j // n] * dense_factor[i % n][j % n]
                          for j in range(n * r)) for i in range(n * r))
    shear_answer = weak_scalar_svp(sheared, n, r)
    assert shear_answer["status"] == "SOLVED" and shear_answer["minimum"] == 3 * n * n
    assert shear_answer["edge"]["nonzero_cross_entries"] == (n * r // 2) ** 2

    from arithmetic_descent import quartic_gram, MINUS
    strong = quartic_gram(3, 2)
    strong_answer = weak_scalar_svp(strong, 4, 1)
    assert strong_answer["status"] == "STRONG_EDGE"
    assert matmul(transpose(MINUS), matmul(strong, MINUS)) == tuple(
        tuple(int(i == j) for j in range(4)) for i in range(4))
    strong_leaf_cases, extended = [], strong
    for levels in (1, 2):
        extended = weak_extension(extended)
        default = weak_scalar_svp(extended, len(extended), 1)
        accepted = weak_scalar_svp(extended, len(extended), 1, leaf_degree=4)
        assert default["status"] == "STRONG_EDGE"
        assert accepted["status"] == "SOLVED" and accepted["minimum"] == 4 ** levels
        strong_leaf_cases.append({"degree": len(extended), "leaf_degree": 4,
                                  "weak_upper_levels": levels, "minimum": accepted["minimum"],
                                  "default_status": default["status"], "solution": accepted})
    limited = weak_scalar_svp(((3, 0), (0, 5)), 1, 2, leaf_node_limit=1)
    assert limited["status"] == "RESOURCE_LIMIT"
    unsupported = weak_scalar_svp(((1, 0), (0, 2)), 2, 1)
    assert unsupported["status"] == "UNSUPPORTED_INPUT"

    report = {"all_checks_passed": True,
              "algorithm": "certified weak scalar collapse, exact LLL plus guarded complete leaf enumeration",
              "dense_growing_degree_family": families,
              "endpoint_weak_bound": endpoint_answer,
              "large_basis_shear": {"shear_bits": shear_size.bit_length(),
                                    "dense_product_factor_degree": n,
                                    "general_H_tensor_family_expected_minimum": 3 * n * n,
                                    "solution": shear_answer},
              "strong_edge_rejection": strong_answer,
              "strong_quartic_leaf_with_weak_upper_edges": strong_leaf_cases,
              "rejected_strong_instance_has_minimum_one_by_integral_isometry": True,
              "resource_limit_is_not_NO": limited,
              "unsupported_input_is_not_NO": unsupported,
              "external_svp_oracle_or_subprocess_used": False,
              "scope": "Free standard coefficient modules with all weak certificates accepted; no universal normalization, arbitrary nonfree input solver, or exterior sampling claim.",
              "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "leaf_lll_source_sha256": hashlib.sha256(Path(__file__).with_name(
                  "deterministic_gram_lll.py").read_bytes()).hexdigest(),
              "enumeration_source_sha256": hashlib.sha256(Path(__file__).with_name(
                  "exact_svp.py").read_bytes()).hexdigest(),
              "elapsed_seconds": round(time.monotonic() - started, 3)}
    destination = Path(__file__).with_suffix(".json")
    destination.write_text(json.dumps(jsonable(report), indent=2) + "\n")
    print(json.dumps({"all_checks_passed": True, "dense_degrees": [x["degree"] for x in families],
                      "endpoint_and_height_independent_leaf_checked": True,
                      "strong_edge_status": strong_answer["status"],
                      "elapsed_seconds": report["elapsed_seconds"]}))


if __name__ == "__main__":
    main()
