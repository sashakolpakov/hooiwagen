"""Exact checks of the trace-to-field-norm graph lift; no optimizer oracle."""
from pathlib import Path
import json

from integral_mixing import block, diagonal
from scalar_schur import (
    add, congruence, energy, identity, inverse, matmul, matrix_vector,
    power, scale, shift_matrix, transpose,
)
from sunit_probe import determinant, multiplication_matrix


def orbit(j, v, n):
    columns, x = [], tuple(v)
    for _ in range(n):
        columns.append(x)
        x = matrix_vector(j, x)
    assert x == tuple(-a for a in v)
    return tuple(zip(*columns))


def check(name, g, j, n, ring_rank, delta, v, bound):
    d = n*ring_rank
    assert len(g) == len(j) == len(v) == len(delta) == d
    assert congruence(g, j) == g
    pi = add(identity(d), scale(-1, j))
    pi_inverse = inverse(pi)
    assert abs(determinant(pi)) == 2**ring_rank
    assert any(a.denominator != 1 for a in matrix_vector(pi_inverse, delta))
    difference = tuple(a-b for a, b in zip(v, delta))
    z = matrix_vector(pi_inverse, difference)
    assert all(a.denominator == 1 for a in z)
    z = tuple(map(int, z))
    assert any(v) and bound >= 1
    tau = 4*(n*bound)**2
    threshold = tau**(n-1)*(tau+n*bound+1)
    vdelta = orbit(j, delta, n)
    first = congruence(g, pi)
    cross = matmul(transpose(pi), matmul(g, vdelta))
    last = add(congruence(g, vdelta), scale(tau, identity(n)))
    lifted_g = block(first, cross, transpose(cross), last)
    lifted_j = diagonal(j, shift_matrix(n))
    assert congruence(lifted_g, lifted_j) == lifted_g
    # Verify the full integral embedding, with a nonsingular basis matrix.
    zero = tuple((0,)*d for _ in range(n))
    embedding = block(pi, vdelta, zero, identity(n))
    ambient_g = diagonal(g, scale(tau, identity(n)))
    assert congruence(ambient_g, embedding) == lifted_g
    assert abs(determinant(embedding)) == 2**ring_rank
    assert determinant(lifted_g) == 4**ring_rank*tau**n*determinant(g)
    # The graph has last projection exactly the identity matrix.
    coordinates = orbit(lifted_j, z+(1,)+(0,)*(n-1), n)
    assert coordinates[d:] == identity(n)
    graph_g = congruence(lifted_g, coordinates)
    vorg = orbit(j, v, n)
    orbit_g = congruence(g, vorg)
    sigma = tuple(row[0] for row in orbit_g)
    assert multiplication_matrix(sigma) == orbit_g
    shifted = (tau+sigma[0],)+sigma[1:]
    assert graph_g == multiplication_matrix(shifted)
    norm = determinant(graph_g)
    # This bound applies for every positive offset, not just the chosen
    # trace-separating one. In ring rank one no graph is destabilizing.
    assert norm**2 >= 4**n*tau**n*determinant(orbit_g)
    scalar_index = None
    if ring_rank == 1:
        scalar_index = abs(determinant(vorg))
        assert scalar_index >= 1
        assert determinant(orbit_g) == determinant(g)*scalar_index**2
        if n >= 2:
            assert norm**2 > determinant(lifted_g)
    m = energy(g, v)
    assert (norm < threshold) == (m <= bound)
    # The linear term never overestimates the norm. On a yes point the
    # higher-order terms are bounded by half a threshold unit.
    linear = tau**n+n*m*tau**(n-1)
    assert norm >= linear
    if m <= bound:
        assert 2*(norm-linear) <= tau**(n-1)
    return {"name": name, "field_degree": n, "ring_rank": ring_rank,
            "lifted_ring_rank": ring_rank+1, "bound": bound, "energy": m,
            "tau": tau, "threshold": str(threshold), "shifted_norm": str(norm),
            "yes": m <= bound, "graph_determinant_identity_verified": True,
            "scalar_orbit_index": scalar_index,
            "rank_one_graph_not_destabilizing_verified": ring_rank == 1 and n >= 2,
            "integral_input_transport_verified": True}


def main():
    records = []
    for n in (2, 4, 8):
        eye, j = identity(n), shift_matrix(n)
        delta = (1,)+(0,)*(n-1)
        for multiple in (1, 3):
            v = tuple(multiple*a for a in delta)
            for bound in (1, 8, 9):
                records.append(check("standard", eye, j, n, 1, delta, v, bound))

    from dyadic_counterexample import make_gram
    recovered = json.loads(Path(__file__).with_name("correlation_search.json").read_text())
    g, j = make_gram(), shift_matrix(16)
    delta = (1,)+(0,)*15
    v = tuple(recovered["short_vector_discovered"])
    for bound in (9, 10, 11):
        records.append(check("norm_97", g, j, 16, 1, delta, v, bound))

    nonfree = json.loads(Path(__file__).with_name("nonfree_class.json").read_text())
    recovered = json.loads(Path(__file__).with_name("nonfree_search.json").read_text())
    g, j = tuple(map(tuple, nonfree["gram"])), tuple(map(tuple, nonfree["action"]))
    delta, v = tuple(nonfree["norm_three_witness"]), tuple(recovered["vector_in_input_basis"])
    for bound in (2, 3, 4):
        records.append(check("nonfree_order_17", g, j, 32, 1, delta, v, bound))

    n = 4
    j = diagonal(shift_matrix(n), shift_matrix(n))
    eye, zero = identity(n), scale(0, identity(n))
    shear = block(eye, add(eye, shift_matrix(n)), zero, eye)
    g = congruence(identity(2*n), shear)
    delta = (1,)+(0,)*(2*n-1)
    pi = add(identity(2*n), scale(-1, j))
    perturbation = matrix_vector(pi, (0,)*n+(1,)+(0,)*(n-1))
    v = tuple(a+b for a, b in zip(delta, perturbation))
    m = energy(g, v)
    for bound in (m-1, m, m+1):
        records.append(check("rank_two_cross_terms", g, j, n, 2, delta, v, bound))
    result = {"records": records, "all_checks_passed": True,
              "input_cases": len(records), "yes_cases": sum(r["yes"] for r in records),
              "no_cases": sum(not r["yes"] for r in records),
              "graph_determinant_optimizer_implemented": False,
              "universal_exact_svp_theorem_proved": False}
    Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({key: result[key] for key in (
        "all_checks_passed", "input_cases", "yes_cases", "no_cases")}))


if __name__ == "__main__":
    main()
