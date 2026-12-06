"""Exact small-instance checks of the pi-adic SVP reduction, not a quantum solver.

G = I + B^T B gives a certified global coordinate bound: E(x) >= ||x||^2.
Every vector that can beat a coordinate unit is therefore enumerated exactly.
Only integer arithmetic is used in enumeration, energies, and pi division.
"""
from itertools import product
from math import isqrt
from pathlib import Path
import json
import random


def shift(v, n):
    return tuple(a for start in range(0, len(v), n)
                 for a in (-v[start + n - 1],) + v[start:start + n - 1])


def divide_pi(v, n):
    """Solve (1-X)y=v; return None when the residue is nonzero."""
    out = []
    for start in range(0, len(v), n):
        block = v[start:start + n]
        twice_first = block[0] - sum(block[1:])
        if twice_first % 2:
            return None
        first = twice_first // 2
        out.append(first)
        for entry in block[1:]:
            first += entry
            out.append(first)
    return tuple(out)


def multiply_pi(v, n):
    return tuple(a - b for a, b in zip(v, shift(v, n)))


def shell(v, n):
    for level in range(n):
        residues = tuple(sum(v[start:start + n]) % 2
                         for start in range(0, len(v), n))
        if any(residues):
            return level, residues
        v = divide_pi(v, n)
        assert v is not None
    return None


def integer_ball(d, energy):
    if d == 0:
        yield ()
        return
    for x in range(-isqrt(energy), isqrt(energy) + 1):
        for tail in integer_ball(d - 1, energy - x * x):
            yield (x,) + tail


def matrix_vector(matrix, v):
    return tuple(sum(a * x for a, x in zip(row, v)) for row in matrix)


def gram_from_operator(operator):
    d = len(operator)
    return tuple(tuple(int(i == j) + sum(operator[k][i] * operator[k][j]
                                        for k in range(d))
                       for j in range(d)) for i in range(d))


def energy(gram, v):
    return sum(a * b for a, b in zip(v, matrix_vector(gram, v)))


def random_module_operator(n, r, rng):
    """A random r-by-r matrix over Z[X]/(X^n+1)."""
    d = n * r
    columns = []
    polynomials = [[tuple(rng.choice((-1, 0, 0, 1)) for _ in range(n))
                    for _ in range(r)] for _ in range(r)]
    for source in range(r):
        column = tuple(a for target in range(r)
                       for a in polynomials[target][source])
        for _ in range(n):
            columns.append(column)
            column = shift(column, n)
    return tuple(tuple(columns[j][i] for j in range(d)) for i in range(d))


def check_case(n, r, operator):
    d = n * r
    gram = gram_from_operator(operator)
    basis = [tuple(int(i == j) for i in range(d)) for j in range(d)]
    # Exact Gram invariance, including all cross terms.
    shifted = [shift(v, n) for v in basis]
    for i, v in enumerate(shifted):
        for j, w in enumerate(shifted):
            assert sum(a * b for a, b in zip(v, matrix_vector(gram, w))) == gram[i][j]
    bound = min(gram[i][i] for i in range(d))
    global_min = bound
    best_by_shell = {}
    checked = 0
    minima = []
    for v in integer_ball(d, bound):
        if not any(v):
            continue
        e = energy(gram, v)
        if e > bound:
            continue
        checked += 1
        if e < global_min:
            global_min, minima = e, [v]
        elif e == global_min:
            minima.append(v)
        key = shell(v, n)
        if key is not None:
            best_by_shell[key] = min(e, best_by_shell.get(key, e))
        else:
            assert all(x % 2 == 0 for x in v)
    assert best_by_shell and min(best_by_shell.values()) == global_min
    assert all(shell(v, n) is not None for v in minima)
    assert len(best_by_shell) <= n * (2 ** r - 1)
    return {"degree": n, "ring_rank": r, "upper_bound": bound,
            "lambda1_squared": global_min, "minima_count": len(minima),
            "vectors_checked": checked, "nonempty_shells_below_bound": len(best_by_shell),
            "shell_query_bound": n * (2 ** r - 1),
            "minimal_shell_levels": sorted({shell(v, n)[0] for v in minima})}


def main():
    rng = random.Random(20261130)
    results = []
    for n, r in ((2, 1), (4, 1), (8, 1), (2, 2), (4, 2)):
        for _ in range(4):
            results.append(check_case(n, r, random_module_operator(n, r, rng)))
    # The inverse map and its membership test are checked independently.
    inverse_checks = 0
    for n in (2, 4, 8):
        for v in product((-1, 0, 1), repeat=n):
            w = divide_pi(v, n)
            assert (w is not None) == (sum(v) % 2 == 0)
            if w is not None:
                assert multiply_pi(w, n) == v
            inverse_checks += 1
    output = {"seed": 20261130, "inverse_checks": inverse_checks,
              "instances": results, "all_checks_passed": True,
              "quantum_solver_implemented": False}
    target = Path(__file__).with_suffix(".json")
    target.write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps({"instances": len(results), "inverse_checks": inverse_checks,
                      "all_checks_passed": True, "results": str(target)}))


if __name__ == "__main__":
    main()
