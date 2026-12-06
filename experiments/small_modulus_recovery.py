"""Exact replay of SMALL_MODULUS_RECOVERY.md.

The modular recovery comparator is bounded rational-LDL enumeration, which
is exponential in general. The uniform quasipolynomial recovery theorem
uses the released canonical-filtration decoder, not this comparator.
Fixture secrets generate simulated residues; the recovery function receives
only the Gram matrix, action, threshold and residue.
"""
from fractions import Fraction
from itertools import product
from math import isqrt
from pathlib import Path
import json
import random

from exact_svp import ldl
from integral_mixing import block, diagonal
from scalar_schur import (
    add, congruence, energy, identity, inverse, matmul, matrix_vector,
    power, scale, shift_matrix, transpose,
)
from sunit_probe import determinant


def modulus(d):
    q = 1
    while q*q < 64*d:
        q *= 2
    assert 64*d <= q*q < 256*d
    return q


def integers(a):
    assert all(Fraction(x).denominator == 1 for row in a for x in row)
    return tuple(tuple(int(x) for x in row) for row in a)


def bounded_cvp(g, target, bound, node_limit=500000):
    """Complete finite-radius CVP comparator with exact pruning."""
    lower, diag = ldl(g)
    n, nodes, answer, x = len(g), 0, [], [0]*len(g)

    def visit(i, used):
        nonlocal nodes
        nodes += 1
        assert nodes <= node_limit, "CVP comparator exceeded its node budget"
        if i < 0:
            distance = energy(g, tuple(Fraction(z)-t for z, t in zip(x, target)))
            assert distance == used <= bound
            answer.append(tuple(x))
            return
        remaining = Fraction(bound)-used
        if remaining < 0:
            return
        center = -target[i]+sum(lower[j][i]*(x[j]-target[j])
                                for j in range(i+1, n))
        r2 = remaining/diag[i]
        den, num = center.denominator, center.numerator
        radius = isqrt(r2.numerator*den*den//r2.denominator)
        lo, hi = -((radius+num)//den), (radius-num)//den
        assert hi-lo+1 <= node_limit-nodes, "One interval exceeds the node budget"
        for z in range(lo, hi+1):
            x[i] = z
            cost = used+diag[i]*(Fraction(z)+center)**2
            if cost <= bound:
                visit(i-1, cost)
        x[i] = 0

    visit(n-1, Fraction(0))
    assert len(answer) == len(set(answer))
    return answer, nodes


def prepare(g, j, n):
    d, q = len(g), modulus(len(g))
    eye, pi = identity(d), add(identity(d), scale(-1, j))
    assert power(j, n) == scale(-1, eye)
    assert congruence(g, j) == g
    s = integers(scale(2, inverse(pi)))
    assert matmul(pi, s) == matmul(s, pi) == scale(2, eye)
    t = scale(q//2, s)
    assert matmul(pi, t) == scale(q, eye)
    assert matmul(t, j) == matmul(j, t)
    h = congruence(g, t)
    assert congruence(h, j) == h
    return q, pi, s, t, h, inverse(t)


def recover(g, j, bound, residue, prepared):
    q, pi, s, t, h, tinv = prepared
    assert all(0 <= z < q for z in residue)
    a = tuple(Fraction(z, 2) for z in matrix_vector(s, residue))
    if any(z.denominator != 1 for z in a):
        return [], 0, False
    a = tuple(map(int, a))
    assert matrix_vector(pi, a) == residue
    target = matrix_vector(tinv, a)
    points, nodes = bounded_cvp(h, target, bound)
    result = []
    for z in points:
        tz = matrix_vector(t, z)
        v = tuple(x-y for x, y in zip(a, tz))
        assert energy(g, v) <= bound
        assert tuple(z % q for z in matrix_vector(pi, v)) == residue
        result.append(v)
    return result, nodes, True


def check_phase(j, secret, n, q, rng):
    """Verify all adjacent-pair phase differences, including their sign."""
    d, checks = len(secret), 0
    states, x = [], tuple(z % q for z in secret)
    for _ in range(2*n):
        states.append(x)
        x = tuple(z % q for z in matrix_vector(j, x))
    assert x == states[0]
    pi_secret = tuple(z % q for z in matrix_vector(add(identity(d), scale(-1, j)), secret))
    dual = transpose(j)
    for _ in range(3):
        y = tuple(rng.randrange(q) for _ in range(d))
        dual_y = y
        for a in range(n):
            even, odd = states[2*a], states[2*a+1]
            old_even = sum(u*v for u, v in zip(y, even))
            old_odd = sum(u*v for u, v in zip(y, odd))
            label = tuple(-z % q for z in dual_y)
            assert (old_odd-old_even-sum(u*v for u, v in zip(label, pi_secret))) % q == 0
            # For geometric samples the difference is the even scalar power.
            assert sum(u*v for u, v in zip(y, even)) % q == sum(
                u*v for u, v in zip(dual_y, secret)) % q
            dual_y = tuple(z % q for z in matrix_vector(dual, matrix_vector(dual, dual_y)))
            checks += 2
    if d == n == 2:
        for a in range(n):
            p = power(dual, 2*a)
            labels = {tuple(-z % q for z in matrix_vector(p, y))
                      for y in product(range(q), repeat=d)}
            assert len(labels) == q**d
    return checks


def change_basis(g, j, v, bits):
    d = len(g)
    c = [list(row) for row in identity(d)]
    column = max(i for i, z in enumerate(v) if z)
    assert column > 0
    c[0][column] = (1 << bits)+3 if bits else 0
    c = tuple(map(tuple, c))
    ci = integers(inverse(c))
    assert matmul(c, ci) == identity(d) and determinant(c) == 1
    return congruence(g, c), integers(matmul(ci, matmul(j, c))), matrix_vector(ci, v)


def main():
    rng, fixtures, records = random.Random(20261201), [], []
    for n in (2, 4, 8):
        fixtures.append(("standard", identity(n), shift_matrix(n), n, 1,
                         (0,)*(n-1)+(1,), 1, (0, 160)))
    from dyadic_counterexample import make_gram
    known = json.loads(Path(__file__).with_name("correlation_search.json").read_text())
    fixtures.append(("norm_97", make_gram(), shift_matrix(16), 16, 1,
                     tuple(known["short_vector_discovered"]), 10, (0, 160)))
    nf = json.loads(Path(__file__).with_name("nonfree_class.json").read_text())
    g, j = tuple(map(tuple, nf["gram"])), tuple(map(tuple, nf["action"]))
    v = tuple(nf["norm_three_witness"])
    fixtures.append(("nonfree_order_17", g, j, 32, 1, v, 3, (0, 160)))
    fixtures.append(("rank_two_nonfree", diagonal(g, scale(4, identity(32))),
                     diagonal(j, shift_matrix(32)), 32, 2, v+(0,)*32, 3, (0,)))
    n, eye = 4, identity(4)
    zero = scale(0, eye)
    c = block(eye, add(eye, shift_matrix(n)), zero, eye)
    fixtures.append(("rank_two_cross_terms", congruence(identity(8), c),
                     diagonal(shift_matrix(n), shift_matrix(n)), n, 2,
                     matrix_vector(integers(inverse(c)), (0,)*7+(1,)), 1, (0, 160)))
    phase_checks = 0
    for name, base_g, base_j, n, rank, base_v, bound, sizes in fixtures:
        if not any(base_v[1:]):
            base_v = matrix_vector(base_j, base_v)
        assert any(base_v[1:])
        for bits in sizes:
            g, j, v = change_basis(base_g, base_j, base_v, bits)
            d = len(g)
            assert d == rank*n and energy(g, v) == bound
            prepared = prepare(g, j, n)
            q, pi = prepared[:2]
            residue = tuple(z % q for z in matrix_vector(pi, v))
            result, nodes, consistent = recover(g, j, bound, residue, prepared)
            assert consistent and result == [v]
            negative = tuple(z % q for z in matrix_vector(pi, tuple(3*z for z in v)))
            no_result, no_nodes, consistent = recover(g, j, bound, negative, prepared)
            assert consistent and not no_result
            pi_inverse = scale(Fraction(1, 2), prepared[2])
            invalid = next(tuple(int(i == k) for i in range(d)) for k in range(d)
                           if any(z.denominator != 1 for z in matrix_vector(
                               pi_inverse, tuple(int(i == k) for i in range(d)))))
            bad, _, consistent = recover(g, j, bound, invalid, prepared)
            assert not consistent and not bad
            centered = tuple((z+q//2) % q-q//2 for z in v)
            centered_energy = energy(g, centered)
            if bits:
                assert max(map(abs, v)) > q and centered_energy > bound, (name, bits)
            phase_checks += check_phase(j, v, n, q, rng)
            records.append({"name": name, "degree": n, "ring_rank": rank,
                            "integer_dimension": d, "basis_shear_bits": bits,
                            "modulus": q, "threshold": bound,
                            "largest_secret_coordinate_bits": max(abs(z).bit_length() for z in v),
                            "centered_lift_energy": str(centered_energy),
                            "positive_CVP_nodes": nodes, "negative_CVP_nodes": no_nodes,
                            "short_vector_recovered": True,
                            "inconsistent_residue_rejected": True})
    report = {"all_checks_passed": True, "records": records,
              "recovery_cases": len(records), "phase_exponent_checks": phase_checks,
              "comparator": "Exponential exact bounded rational-LDL enumeration",
              "published_quantum_decoder_executed": False,
              "metric_dependent_phase_factory_implemented": False,
              "universal_exact_svp_proved": False}
    Path(__file__).with_suffix(".json").write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps({k: report[k] for k in (
        "all_checks_passed", "recovery_cases", "phase_exponent_checks")}))


if __name__ == "__main__":
    main()
