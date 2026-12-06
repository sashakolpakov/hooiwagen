"""Exact small replay for scattered agreement with an arbitrary modular row.

Run with python-flint: python3 experiments/scattered_modular_windows.py

This is a designed fixture, not a discovery experiment.  On alternate sites
of the nonnative 5-cycle the row is (rho-omega)(1+rho^4); the other entries
are seeded unrelated units.  Every four-start subset is tried for offsets
1, 2, 3.  Failed LLL norm tests remain explicitly uncertified.  An independent
half-ball join measures coverage; it is not used to choose an interpolation
row or to enumerate any physical leaf.
"""

import json
from collections import Counter
from itertools import combinations
from math import comb, isqrt
from random import Random

from flint import fmpz, fmpz_mat
from folded_anchor_windows import energy, evaluate, integer_rows
from folded_window_interpolation import interpolation_basis, skew_matrix
from native_torus_arithmetic import direct_ball


def fixture(n, p, omega, seed):
    roots = []
    rho = pow(omega, 3, p)
    for _ in range(n // 2):
        roots.append(rho)
        rho = pow(rho, 5, p)
    assert rho == roots[0] and len(set(roots)) == n // 2
    assert omega not in roots
    rng = Random(seed)
    row = [((r - omega) * (1 + pow(r, 4, p))) % p
           if i % 2 == 0 else rng.randrange(1, p)
           for i, r in enumerate(roots)]
    assert all(row)
    return roots, row


def scalar_agreement(word, roots, row, p):
    counts = Counter(evaluate(word, r, p) * pow(w, -1, p) % p
                     for r, w in zip(roots, row))
    return max(counts.values()), sorted(counts.items())


def local_agreement(word, starts, offset, roots, row, p):
    size = len(roots)
    return all((row[(i + offset) % size] * evaluate(word, roots[i], p)
                - row[i] * evaluate(word, roots[(i + offset) % size], p)) % p == 0
               for i in starts)


def physical_leaf(matrix, bound, p, omega):
    """Enumerate free ORIGINAL integer digits, not rational kernel parameters."""
    n = len(matrix)
    echelon, denominator, rank = fmpz_mat(matrix).rref()
    rows = integer_rows(echelon)[:rank]
    denominator = int(denominator)
    pivots = [next(j for j, value in enumerate(row) if value) for row in rows]
    assert n not in pivots  # homogeneous operator, with a zero marker column
    free = [j for j in range(n) if j not in pivots]
    word = [0] * n
    nodes = 0
    words = set()

    def visit(level, used):
        nonlocal nodes
        nodes += 1
        if level < len(free):
            j = free[level]
            radius = isqrt(bound - used)
            for value in range(-radius, radius + 1):
                word[j] = value
                visit(level + 1, used + value * value)
            return
        for row, j in zip(rows, pivots):
            numerator = row[-1] - sum(row[k] * word[k] for k in free)
            if numerator % denominator:
                return
            word[j] = numerator // denominator
        if not 0 < energy(word) <= bound or evaluate(word, omega, p):
            return
        assert all(sum(a * b for a, b in zip(row[:-1], word)) == row[-1]
                   for row in matrix)
        words.add(tuple(word))

    visit(0, 0)
    return words, len(free), nodes


def run():
    n, p, omega, bound, required, seed = 16, 65537, 2, 5, 4, 20261203
    assert fmpz(p).is_prime() and pow(omega, n, p) == p - 1
    roots, row = fixture(n, p, omega, seed)
    found = set()
    certified = []
    summaries = []
    total_nodes = 0
    for offset in range(1, 4):
        eligible = 0
        uncertified = []
        best_norm = None
        for starts in combinations(range(len(roots)), required):
            normals = [(roots[i], [row[(i + offset) % len(row)], -row[i] % p])
                       for i in starts]
            basis, index = interpolation_basis(n, p, normals)
            assert index == required
            reduced, transform = basis.lll(delta=.99, eta=.51,
                                            gram="exact", transform=True)
            assert abs(transform.det()) == 1 and transform * basis == reduced
            candidates = integer_rows(reduced)
            norm = min(map(energy, candidates))
            best_norm = norm if best_norm is None else min(best_norm, norm)
            passing = [c for c in candidates
                       if p ** (2 * required) > ((2 * bound) * energy(c)) ** n]
            if not passing:
                uncertified.append(list(starts))
                continue
            eligible += 1
            c = min(passing, key=energy)
            for root, normal in normals:
                values = [evaluate(c[j*n:(j+1)*n], root, p) for j in range(2)]
                assert (values[0] * normal[1] - values[1] * normal[0]) % p == 0
            # Two nonconsecutive coefficients, then a zero affine marker.
            padded = c[:n] + [0] * (n * (offset - 1)) + c[n:] + [0] * n
            matrix = skew_matrix(padded, n)
            words, dimension, nodes = physical_leaf(matrix, bound, p, omega)
            assert dimension <= 2 * offset
            total_nodes += nodes
            accepted = {w for w in words
                        if scalar_agreement(w, roots, row, p)[0] >= required}
            found.update(accepted)
            certified.append({"offset": offset, "starts": list(starts),
                              "coefficient_squared_norm": energy(c),
                              "coefficient_blocks": [
                                  [(j, v) for j, v in enumerate(c[t*n:(t+1)*n]) if v]
                                  for t in range(2)],
                              "strict_norm_test": {
                                  "left": [p, 2 * required],
                                  "right": [(2 * bound) * energy(c), n]},
                              "physical_dimension": dimension, "grid_nodes": nodes,
                              "native_leaf_words": len(words), "accepted": len(accepted),
                              "_matrix": matrix, "_words": words})
        summaries.append({"offset": offset, "branches": comb(len(roots), required),
                          "certified": eligible,
                          "uncertified": len(uncertified), "best_lll_squared_norm": best_norm,
                          "uncertified_start_subsets": uncertified})

    # Independent physical half-ball enumeration, only after the actual search.
    truth = direct_ball(n, p, omega, bound)
    qualifying = {w for w in truth
                  if scalar_agreement(w, roots, row, p)[0] >= required}
    for branch in certified:
        local = {w for w in truth if local_agreement(
            w, branch["starts"], branch["offset"], roots, row, p)}
        assert local <= branch.pop("_words")
        matrix = branch.pop("_matrix")
        assert all(all(sum(a*b for a, b in zip(r[:-1], w)) == r[-1]
                       for r in matrix) for w in local)
        branch["independent_local_witnesses_covered"] = len(local)
    assert found <= qualifying
    designed_minimum = (-2, 1) + (0,) * (n - 2)
    assert designed_minimum in found and tuple(-x for x in designed_minimum) in found
    return {"fixture": "designed alternating-site modular rank-one table",
            "n": n, "p": p, "omega": omega, "cap": bound, "required_sites": required,
            "seed": seed, "cycle_roots": roots, "table": row,
            "offsets": summaries, "certified_branches": certified,
            "physical_grid_nodes": total_nodes, "found": len(found),
            "found_words": [{"word": list(w), "energy": energy(w),
                             "scalar_counts": scalar_agreement(w, roots, row, p)[1]}
                            for w in sorted(found)],
            "independent_native_ball_count": len(truth),
            "independent_native_minimum": min(map(energy, truth)),
            "independent_qualifying_count": len(qualifying),
            "missing_qualifying_words": [list(w) for w in sorted(qualifying - found)],
            "matches_independent_qualifying_set": found == qualifying,
            "finite_density_guarantee_used": False,
            "scope": "certified branches are exact; failed norm tests remain uncertified",
            "status": "PASS"}


if __name__ == "__main__":
    print(json.dumps(run(), sort_keys=True))
