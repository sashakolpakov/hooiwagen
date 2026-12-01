"""Research enumeration with exact rational pruning.

PARI/GP supplies only a proposed unimodular basis and a witness upper bound.
Every basis identity is checked with integers. Complete enumeration uses exact
LDL arithmetic and integer square-root bounds, with no floating-point pruning.
This is an exponential research verifier, not a quasipolynomial SVP algorithm.
"""
from fractions import Fraction
from math import isqrt
import json
import subprocess

from sunit_probe import determinant


def transpose(a):
    return tuple(zip(*a))


def matmul(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(row, column)) for column in zip(*b))
                 for row in a)


def matrix_vector(a, x):
    return tuple(sum(z * y for z, y in zip(row, x)) for row in a)


def energy(g, x):
    return sum(z * y for z, y in zip(x, matrix_vector(g, x)))


def ldl(g):
    n = len(g)
    lower = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    diagonal = []
    for i in range(n):
        d = Fraction(g[i][i]) - sum(lower[i][k] ** 2 * diagonal[k] for k in range(i))
        if d <= 0:
            raise ValueError("The integer Gram matrix is not positive definite")
        diagonal.append(d)
        for j in range(i + 1, n):
            lower[j][i] = (Fraction(g[j][i]) - sum(
                lower[j][k] * lower[i][k] * diagonal[k] for k in range(i))) / d
    assert all(sum(lower[i][k] * diagonal[k] * lower[j][k] for k in range(n)) == g[i][j]
               for i in range(n) for j in range(n))
    return lower, diagonal


def gp_proposal(g, timeout=30):
    n = len(g)
    matrix = "[" + ";".join(",".join(str(int(z)) for z in row) for row in g) + "]"
    script = ("default(realprecision,100);\n"
              f"taskgram={matrix};\n"
              "tasku=qflllgram(taskgram);\n"
              "taskh=tasku~*taskgram*tasku;\n"
              "taskv=qfminim(taskh,,1,2);\n"
              f'print("U=",vector({n},i,vector({n},j,tasku[i,j])));\n'
              'print("v=",Vec(taskv[3][,1]));\n')
    result = subprocess.run(["/opt/homebrew/bin/gp", "-fq"], input=script,
                            text=True, capture_output=True, timeout=timeout)
    lines = dict(line.split("=", 1) for line in result.stdout.splitlines()
                 if line.startswith(("U=", "v=")))
    if result.returncode or set(lines) != {"U", "v"}:
        raise RuntimeError("PARI proposal failed: " + result.stderr[-1000:])
    u = tuple(tuple(z for z in row) for row in json.loads(lines["U"]))
    v = tuple(json.loads(lines["v"]))
    assert len(u) == n and all(len(row) == n for row in u) and len(v) == n
    assert all(isinstance(z, int) for row in u for z in row)
    assert all(isinstance(z, int) for z in v)
    assert abs(determinant(u)) == 1
    h = matmul(transpose(u), matmul(g, u))
    bound = energy(h, v)
    assert any(v) and bound > 0
    return u, h, bound


class NodeLimit(Exception):
    pass


def enumerate_minimum(g, bound, node_limit=1000000):
    """List all nonzero minimum vectors below a known witness upper bound."""
    n = len(g)
    lower, diagonal = ldl(g)
    x = [0] * n
    best, minima, nodes = int(bound), [], 0

    def visit(i, used):
        nonlocal best, minima, nodes
        nodes += 1
        if nodes > node_limit:
            raise NodeLimit(f"Enumeration exceeded {node_limit} nodes")
        if i < 0:
            if not any(x):
                return
            exact = energy(g, x)
            assert exact == used and exact <= best
            if exact < best:
                best, minima = exact, []
            minima.append(tuple(x))
            return
        remaining = Fraction(best) - used
        if remaining < 0:
            return
        center = sum(lower[j][i] * x[j] for j in range(i + 1, n))
        radius_squared = remaining / diagonal[i]
        # k=den*x_i+num is an integer. Its exact allowed range follows from
        # k^2 <= radius_squared*den^2, using only integer square roots.
        denominator, numerator = center.denominator, center.numerator
        radius = isqrt((radius_squared.numerator * denominator ** 2) // radius_squared.denominator)
        lo = -((radius + numerator) // denominator)
        hi = (radius - numerator) // denominator
        if hi - lo + 1 > node_limit - nodes:
            raise NodeLimit("One exact enumeration interval exceeds the node budget")
        for z in sorted(range(lo, hi + 1), key=lambda z: abs(denominator * z + numerator)):
            x[i] = z
            contribution = diagonal[i] * (Fraction(z) + center) ** 2
            if used + contribution <= best:
                visit(i - 1, used + contribution)
        x[i] = 0

    visit(n - 1, Fraction(0))
    assert minima and all(energy(g, x) == best for x in minima)
    assert len(set(minima)) == len(minima)
    return best, tuple(minima), nodes


def solve(g, node_limit=1000000):
    u, h, upper = gp_proposal(g)
    minimum, reduced_minima, nodes = enumerate_minimum(h, upper, node_limit=node_limit)
    minima = tuple(matrix_vector(u, v) for v in reduced_minima)
    assert all(energy(g, x) == minimum for x in minima)
    return {"minimum": minimum, "minima": minima, "enumeration_nodes": nodes,
            "unimodular_basis": u, "reduced_gram": h, "witness_upper_bound": upper,
            "exact_enumeration_completed": True}


def self_check():
    from arithmetic_descent import quartic_gram
    for n in (2, 4, 8):
        g = tuple(tuple(int(i == j) for j in range(n)) for i in range(n))
        r = solve(g)
        assert r["minimum"] == 1 and len(r["minima"]) == 2 * n
    for c, a, expected in ((3, 2, 1), (7, 4, 5)):
        r = solve(quartic_gram(c, a))
        assert r["minimum"] == expected and len(r["minima"]) == 8
    return {"cases": 5, "all_checks_passed": True}


if __name__ == "__main__":
    print(json.dumps(self_check()))
