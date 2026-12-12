"""Exact promised primitive search with a certified integral block comparison.

Uses the block support theorem, exact 3/4 Gram-LLL, and exact sphere
endpoints. The comparison and output witnesses are checked. The kernel
minimum promise is an input promise, not certified by the solver. A GS
runtime guard returns explicit failure on potentially unpromised inputs.
This is a subclass algorithm, not the sought general cyclotomic solver.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
from pathlib import Path
import hashlib
import json

from deterministic_gram_lll import lll_basis
from exact_svp import energy, ldl, matrix_vector
from scalar_schur import congruence, shift_matrix


def psd(a):
    """Exact rational PSD test, including singular matrices."""
    a = [list(map(F, row)) for row in a]
    n = len(a)
    if any(len(row) != n for row in a):
        return False
    if any(a[i][j] != a[j][i] for i in range(n) for j in range(n)):
        return False
    while a:
        n = len(a)
        if any(a[i][i] < 0 for i in range(n)):
            return False
        pivot = next((i for i in range(n) if a[i][i] > 0), None)
        if pivot is None:
            return all(z == 0 for row in a for z in row)
        order = [pivot] + [i for i in range(n) if i != pivot]
        a = [[a[i][j] for j in order] for i in order]
        p = a[0][0]
        a = [[a[i][j] - a[i][0] * a[0][j] / p
              for j in range(1, n)] for i in range(1, n)]
    return True


def binary_rank(phi):
    rows = [sum((z % 2) << j for j, z in enumerate(row)) for row in phi]
    pivots = {}
    for row in rows:
        while row:
            j = row.bit_length() - 1
            if j in pivots:
                row ^= pivots[j]
            else:
                pivots[j] = row
                break
    return len(pivots)


def syndrome(phi, x):
    return tuple(sum(z * y for z, y in zip(row, x)) % 2 for row in phi)


def checked_comparison(g, g0, blocks, a, b):
    n = len(g)
    assert n > 0 and all(len(row) == n for row in g)
    assert all(isinstance(z, int) for row in g for z in row)
    assert all(g[i][j] == g[j][i] for i in range(n) for j in range(n))
    assert sorted(i for block in blocks for i in block) == list(range(n))
    assert all(block for block in blocks)
    assert len(g0) == n and all(len(row) == n for row in g0)
    owner = {i: j for j, block in enumerate(blocks) for i in block}
    assert all(g0[i][j] == 0 for i in range(n) for j in range(n)
               if owner[i] != owner[j])
    ldl(g)
    ldl(g0)
    a, b = F(a), F(b)
    assert 0 < a <= b
    assert psd([[g[i][j] - a * g0[i][j] for j in range(n)] for i in range(n)])
    assert psd([[b * g0[i][j] - g[i][j] for j in range(n)] for i in range(n)])
    return a, b


def sphere_coset_minimum(g, bound, phi, target):
    """Complete supported search, or explicit failure of the necessary GS guard."""
    d = len(g)
    basis = lll_basis(g)
    reduced = congruence(g, basis)
    mu, norms = ldl(reduced)
    # On a promised input every nonzero v has 4q(v)>B, since 2v is in K.
    # LLL then implies this strict GS bound. No uncapped search is run.
    if not all(z * (1 << (d + 1)) > bound for z in norms):
        return {"status": "promise_guard_failed", "nodes": 0}
    node_cap = 1 << (d * (d + 2) + 1)
    coeff = [0] * d
    nodes, best, witness = 0, None, None

    def enter(i, used):
        nonlocal nodes, best, witness
        nodes += 1
        if nodes > node_cap:
            raise RuntimeError("The exact LLL enumeration node bound was exceeded")
        if i < 0:
            x = matrix_vector(basis, coeff)
            assert energy(g, x) == used <= bound
            if syndrome(phi, x) == target and (best is None or used < best):
                best, witness = int(used), x
            return None
        remaining = F(bound) - used
        center = sum(mu[j][i] * coeff[j] for j in range(i + 1, d))
        radius2 = remaining / norms[i]
        den, num = center.denominator, center.numerator
        radius = isqrt((radius2.numerator * den * den) // radius2.denominator)
        lo, hi = -((radius + num) // den), (radius - num) // den
        return i, used, center, iter(range(lo, hi + 1))

    # An explicit DFS stack avoids an interpreter recursion-depth restriction.
    stack = [enter(d - 1, F(0))]
    while stack:
        i, used, center, choices = stack[-1]
        try:
            z = next(choices)
        except StopIteration:
            coeff[i] = 0
            stack.pop()
            continue
        coeff[i] = z
        next_used = used + norms[i] * (F(z) + center) ** 2
        assert next_used <= bound
        child = enter(i - 1, next_used)
        if child is not None:
            stack.append(child)
    return {"status": "found" if witness is not None else "empty_under_promise",
            "minimum": best, "witness": witness, "nodes": nodes,
            "node_cap_bits": node_cap.bit_length(), "gs_guard_checked": True}


def solve(g, g0, blocks, a, b, phi, target, bound):
    """Exact search below B, complete under the stated kernel promise.

    K={x:phi*x=0 mod2}, C={x:phi*x=target mod2}. Inputs additionally
    require lambda_1(K)^2>B. A returned vector is always checked;
    'empty_under_promise' uses that unverified mathematical promise.
    """
    a, b = checked_comparison(g, g0, blocks, a, b)
    n, r = len(g), len(phi)
    assert isinstance(bound, int) and bound >= 1
    assert all(len(row) == n for row in phi) and binary_rank(phi) == r
    target = tuple(z % 2 for z in target)
    assert len(target) == r and any(target)
    kappa = b / a
    ceil_kappa = -((-kappa.numerator) // kappa.denominator)
    support_bound = min(len(blocks), r + (r + 1) * (ceil_kappa - 1))
    best, witness, nodes, supports = None, None, 0, 0
    for count in range(1, support_bound + 1):
        for selected in combinations(range(len(blocks)), count):
            coords = tuple(i for j in selected for i in blocks[j])
            local_g = tuple(tuple(g[i][j] for j in coords) for i in coords)
            local_phi = tuple(tuple(row[i] for i in coords) for row in phi)
            result = sphere_coset_minimum(local_g, bound, local_phi, target)
            supports += 1
            nodes += result["nodes"]
            if result["status"] == "promise_guard_failed":
                return {"status": "promise_guard_failed", "supports_checked": supports,
                        "enumeration_nodes": nodes}
            if result["witness"] is not None and (best is None or result["minimum"] < best):
                best = result["minimum"]
                x = [0] * n
                for i, z in zip(coords, result["witness"]):
                    x[i] = z
                witness = tuple(x)
                assert energy(g, witness) == best <= bound
                assert syndrome(phi, witness) == target
    return {"status": "found" if witness is not None else "empty_under_promise",
            "minimum": best, "witness": witness, "support_bound": support_bound,
            "supports_checked": supports, "enumeration_nodes": nodes,
            "comparison_checked": True}


def orbit_family(n, h, u):
    r = len(h)
    t = shift_matrix(n)
    orbit = [tuple(u)]
    for _ in range(1, n):
        orbit.append(matrix_vector(t, orbit[-1]))
    norm = sum(z * z for z in u)
    c = n * norm
    corr = [[sum(v[i] * v[j] for v in orbit) for j in range(n)] for i in range(n)]
    g = tuple(tuple((c * int(i == j) + corr[i][j]) * h[a][b]
                    for j in range(n) for b in range(r))
              for i in range(n) for a in range(r))
    g0 = tuple(tuple(c * int(i == j) * h[a][b]
                     for j in range(n) for b in range(r))
               for i in range(n) for a in range(r))
    blocks = tuple(tuple(i * r + a for a in range(r)) for i in range(n))
    phi = tuple(tuple(int(j % r == a) for j in range(n * r)) for a in range(r))
    return g, g0, blocks, phi, c, norm


def replay():
    assert psd([[0, 0], [0, 1]]) and psd([[1, 1], [1, 1]])
    assert not psd([[0, 1], [1, 0]]) and not psd([[1, 2], [2, 1]])
    cases = []
    for n in (2, 4, 8):
        u = tuple(1 + (i % 3 == 0) for i in range(n))
        g, g0, blocks, phi, c, norm = orbit_family(n, ((1,),), u)
        expected = c + norm
        for bound in (expected - 1, expected):
            assert bound < 2 * c  # Analytic kernel lower bound, not inferred from search.
            result = solve(g, g0, blocks, 1, 2, phi, (1,), bound)
            assert result["minimum"] == (expected if bound == expected else None)
            cases.append({"degree": n, "rank": 1, "bound": bound, **result})
    # Arbitrarily poor within-block coefficient condition and enormous witnesses.
    # H=U^T A2 U, with U=[[1,M],[0,1]], has integer minimum two.
    shear = 10 ** 30 + 2
    h = ((2, 2 * shear + 1), (2 * shear + 1, 2 * shear * shear + 2 * shear + 2))
    g, g0, blocks, phi, c, norm = orbit_family(4, h, (1, 2, -1, 1))
    expected = 2 * (c + norm)
    for bound in (expected - 1, expected):
        assert bound < 4 * c  # Every nonzero H-vector has energy >=2.
        result = solve(g, g0, blocks, 1, 2, phi, (shear % 2, 1), bound)
        assert result["minimum"] == (expected if bound == expected else None)
        cases.append({"degree": 4, "rank": 2, "shear_bits": shear.bit_length(),
                      "bound": bound, **result})
    # Independent exhaustive check on a small supported case, including a boundary hit.
    g = ((2, 1), (1, 2))
    phi, target = ((1, 1),), (1,)
    for bound in (1, 2, 3):
        brute = [energy(g, x) for x in product(range(-3, 4), repeat=2)
                 if syndrome(phi, x) == target and energy(g, x) <= bound]
        got = sphere_coset_minimum(g, bound, phi, target)
        assert got["minimum"] == (min(brute) if brute else None)
    guard = sphere_coset_minimum(((1, 0), (0, 1)), 100, ((1, 1),), (1,))
    assert guard["status"] == "promise_guard_failed"
    sources = (Path(__file__), Path(__file__).with_name('deterministic_gram_lll.py'))
    return {"scope": "certified integral-block promised primitive solver only",
            "cases": cases, "exact_endpoint_crosschecks": 3,
            "unpromised_runtime_guard_checked": True,
            "source_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},
            "all_checks_passed": True}


if __name__ == '__main__':
    report = replay()
    Path(__file__).with_suffix('.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({"cases": len(report['cases']),
                      "enumeration_nodes": sum(c['enumeration_nodes'] for c in report['cases']),
                      "all_checks_passed": report['all_checks_passed']}))
