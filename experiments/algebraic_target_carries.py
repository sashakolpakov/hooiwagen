"""Exact bounded-energy fibers in Q[T]/F, with independent small-box audits."""

import argparse
from itertools import product
from math import gcd, isqrt, lcm

import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form


def scaled_rows(matrix):
    denominator = lcm(*(int(sp.denom(x)) for x in matrix))
    rows = [tuple(int(denominator * x) for x in row) for row in matrix.tolist()]
    return rows, denominator


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def remainder_columns(poly, n):
    degree = len(poly) - 1
    if degree < 1 or not poly[0] or not poly[-1] or gcd(*poly) != 1:
        raise ValueError("expected primitive nonconstant F with nonzero endpoints")
    col = [sp.Integer(1)] + [sp.Integer(0)] * (degree - 1)
    columns = []
    for _ in range(n):
        columns.append(col)
        high = col[-1] / poly[-1]
        col = [a - high * b for a, b in zip([0] + col[:-1], poly)]
    return sp.Matrix(columns).T


def suffix_gate(matrix):
    """Accept integer image, then test the minimum real lift's squared norm."""
    basis = hermite_normal_form(matrix)
    if not basis.cols:
        return lambda residual, budget: not any(residual)
    rows = list(basis.T.rref()[1])
    reduced = matrix.extract(rows, list(range(matrix.cols)))
    small_basis = basis.extract(rows, list(range(basis.cols)))
    inverse, denominator = scaled_rows(small_basis.inv())
    span, span_den = scaled_rows(basis * small_basis.inv())
    gram, gram_den = scaled_rows((reduced * reduced.T).inv())

    def affordable(residual, budget):
        if not any(residual):
            return True
        v = tuple(residual[i] for i in rows)
        if any(dot(row, v) % denominator for row in inverse):
            return False
        if len(v) < len(residual) and any(
            dot(row, v) != span_den * r for row, r in zip(span, residual)
        ):
            return False
        return sum(x * dot(row, v) for x, row in zip(v, gram)) <= budget * gram_den

    return affordable


class RemainderFiber:
    def __init__(self, poly, n):
        columns = remainder_columns(poly, n)
        rows, self.scale = scaled_rows(columns)
        matrix = sp.Matrix(rows)
        self.columns = list(zip(*rows))
        self.gates = [suffix_gate(matrix[:, k:]) for k in range(n + 1)]

    def remainder(self, word):
        return tuple(dot(row, word) for row in zip(*self.columns))

    def solve(self, target, budget):
        """Return a shortest nonzero word in the fiber, or None, and peak width."""
        if not self.gates[0](target, budget):
            return None, 0
        states = {(target, False): (0, ())}
        width = 1
        for k, col in enumerate(self.columns):
            next_states = {}
            for (residual, nonzero), (energy, prefix) in states.items():
                limit = isqrt(budget - energy)
                for digit in range(-limit, limit + 1):
                    new_energy = energy + digit * digit
                    new_residual = tuple(a - digit * b for a, b in zip(residual, col))
                    if not self.gates[k + 1](new_residual, budget - new_energy):
                        continue
                    key = new_residual, nonzero or digit != 0
                    if key not in next_states or new_energy < next_states[key][0]:
                        next_states[key] = new_energy, prefix + (digit,)
            states = next_states
            width = max(width, len(states))
        return states.get(((0,) * len(target), True)), width


def native_fixture():
    n, p, omega = 32, 641, 2
    assert sp.isprime(p) and pow(omega, n, p) == p - 1
    solver = RemainderFiber((-omega, 1), n)
    solution, width = solver.solve((p,), 5)
    assert solution is not None
    energy, word = solution
    assert energy == sum(x * x for x in word) == 3
    assert sum(x * 2**i for i, x in enumerate(word)) == p
    # At squared energy one or two the only possibilities are units and binomials.
    assert len({s * pow(omega, i, p) % p for i in range(n) for s in (-1, 1)}) == 2 * n
    print(f"n={n} p={p} omega={omega} target={p} min={energy} peak={width}",
          [(i, x) for i, x in enumerate(word) if x])


def complete_linear_fixture():
    n, p, alpha, budget = 16, 65537, 2, 5
    assert sp.isprime(p) and pow(alpha, n, p) == p - 1
    solver = RemainderFiber((-alpha, 1), n)
    radius = isqrt(budget * sum(alpha ** (2 * j) for j in range(n)))
    levels = range(-(radius // p), radius // p + 1)
    answers = [solver.solve((j * p,), budget) for j in levels]
    least = min(result[0] for result, _ in answers if result is not None)
    assert len(answers) == 3 and least == 5
    print(f"n={n} p={p} targets={len(answers)} global_min={least}",
          "peak", max(width for _, width in answers))


def audit():
    n, budget = 5, 3
    for poly in ((-2, -1, 2), (9, -12, 4), (-6, 1, 2), (2, 0, 1)):
        solver = RemainderFiber(poly, n)
        wanted = {}
        for word in product((-1, 0, 1), repeat=n):
            energy = dot(word, word)
            if 0 < energy <= budget:
                key = solver.remainder(word)
                wanted[key] = min(wanted.get(key, budget + 1), energy)
        tests = set(wanted) | {(0, 0), (121, -99), (-37, 125)}
        for key in tests:
            result, _ = solver.solve(key, budget)
            actual = result[0] if result is not None else budget + 1
            assert actual == wanted.get(key, budget + 1), (poly, key, actual)
            if result is not None:
                assert solver.remainder(result[1]) == key and dot(result[1], result[1]) == actual
        print(f"F={poly} audited={len(tests)}")
    alpha = 2**512
    solver = RemainderFiber((-alpha, 1), 7)
    word = (1, -1, 0, 0, 0, 0, 1)
    target = solver.remainder(word)
    result, width = solver.solve(target, 5)
    assert result == (3, word)
    print(f"targetBits={target[0].bit_length()} peak={width} min={result[0]}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    native_fixture()
    complete_linear_fixture()
    if args.audit:
        audit()
