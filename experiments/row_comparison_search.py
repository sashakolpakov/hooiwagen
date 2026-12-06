"""Exact row-comparison SVP search; the number of listed outputs is charged.

For q(x)=sum_j w_j ||A_j x||^2 on a full additive sublattice L of R_n^r, retain a
nonzero lattice anchor z_V in the kernel of every proper independent row
span V. If q(x)<q(z_V), one fresh row satisfies ||A_j x||^2<||A_j z_V||^2.
List those integer coefficient outputs and increase the field rank. At full
rank solve exactly, then verify integrality, original membership and energy.

This is a finite exact search, not an unconditional quasipolynomial bound on
the output lists. A resource cap returns RESOURCE_LIMIT, never a negative
SVP answer. Only Python's standard library is used.
"""
from fractions import Fraction as Q
from math import isqrt, lcm
import json
import time


def mm(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def mv(a, x):
    return tuple(sum(u * v for u, v in zip(row, x)) for row in a)


def rref(a, columns):
    """Rational row reduction, allowing an appended right-hand side."""
    a = [list(map(Q, row)) for row in a]
    pivots = []
    for col in range(columns):
        p = next((i for i in range(len(pivots), len(a)) if a[i][col]), None)
        if p is None:
            continue
        k = len(pivots)
        a[k], a[p] = a[p], a[k]
        scale = a[k][col]
        a[k] = [x / scale for x in a[k]]
        for i in range(len(a)):
            if i != k and a[i][col]:
                scale = a[i][col]
                a[i] = [x - scale * y for x, y in zip(a[i], a[k])]
        pivots.append(col)
    return a, pivots


def inverse(a):
    d = len(a)
    work, pivots = rref([list(row) + [int(i == j) for j in range(d)]
                         for i, row in enumerate(a)], d)
    if len(pivots) != d:
        raise ValueError("matrix must be invertible")
    return [row[d:] for row in work]


def kernel_vector(a, d):
    work, pivots = rref(a, d)
    free = next((i for i in range(d) if i not in pivots), None)
    if free is None:
        raise ValueError("proper row span must have a nonzero kernel")
    x = [Q(i == free) for i in range(d)]
    for i, p in enumerate(pivots):
        x[p] = -work[i][free]
    denominator = lcm(*(z.denominator for z in x))
    return tuple(int(denominator * z) for z in x)


def mul(a, b):
    n = len(a)
    out = [0] * n
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[(i + j) % n] += (-1 if i + j >= n else 1) * x * y
    return tuple(out)


def row_matrix(row, n):
    """Coefficient matrix of an actual R_n-linear row, X^n=-1."""
    columns = []
    for a in row:
        for j in range(n):
            columns.append(mul(a, tuple(int(i == j) for i in range(n))))
    return [list(col) for col in zip(*columns)]


def integer_ball(d, bound):
    """Each integer vector of squared coefficient norm <= bound, exactly once."""
    if bound < 0:
        return
    x = [0] * d

    def visit(i, remaining):
        if i == d:
            yield tuple(x)
            return
        radius = isqrt(remaining)
        for z in range(-radius, radius + 1):
            x[i] = z
            yield from visit(i + 1, remaining - z * z)

    yield from visit(0, bound)


class ResourceLimit(Exception):
    pass


class RowSearch:
    def __init__(self, n, r, basis, rows, weights, cap=1_000_000):
        d = n * r
        if n < 1 or n & (n - 1) or r < 1 or not rows:
            raise ValueError("positive ring rank and power-of-two degree required")
        if len(basis) != d or any(len(row) != d for row in basis):
            raise ValueError("basis must be square of dimension n*r")
        if any(type(x) is not int for row in basis for x in row):
            raise ValueError("basis entries must be integers")
        if len(weights) != len(rows) or any(Q(w) <= 0 for w in weights):
            raise ValueError("one positive rational weight per row required")
        if any(len(row) != r or any(len(a) != n or any(type(x) is not int for x in a)
                                    for a in row) for row in rows):
            raise ValueError("rows must be integral R_n-linear forms")
        if type(cap) is not int or cap < 1:
            raise ValueError("positive integer operation cap required")
        self.n, self.r, self.d = n, r, d
        self.basis, self.binv = basis, inverse(basis)
        self.maps = [row_matrix(row, n) for row in rows]
        self.weights = tuple(map(Q, weights))
        self.cap = cap
        stacked = [z for a in self.maps for z in a]
        if len(rref(stacked, d)[1]) != d:
            raise ValueError("the rows must span the field dual (positive form)")
        self.stats = {key: 0 for key in ("work", "states", "listed_outputs", "full_rank_solves",
                                      "nonintegral_rejections", "membership_rejections",
                                      "zero_rejections", "energy_improvements")}
        self.anchors, self.inverses, self.seen = {}, {}, set()
        self.best, self.vector = None, None
        self.improvements = []

    def charge(self):
        self.stats["work"] += 1
        if self.stats["work"] > self.cap:
            raise ResourceLimit

    def row_values(self, x):
        return tuple(mv(a, x) for a in self.maps)

    def energy(self, x):
        return sum(w * sum(z * z for z in y)
                   for w, y in zip(self.weights, self.row_values(x)))

    def member(self, x):
        return all(z.denominator == 1 for z in mv(self.binv, x))

    def update(self, x, reason, rows):
        value = self.energy(x)
        if any(x) and (self.best is None or value < self.best):
            assert self.member(x)
            self.best, self.vector = value, tuple(x)
            self.stats["energy_improvements"] += 1
            self.improvements.append({"energy": value, "reason": reason, "rows": rows,
                                      "vector": tuple(x)})

    def anchor(self, ids):
        if ids not in self.anchors:
            a = [row for j in ids for row in self.maps[j]]
            z = mv(self.basis, kernel_vector(mm(a, self.basis), self.d))
            assert any(z) and all(not any(mv(self.maps[j], z)) for j in ids)
            assert self.member(z)
            self.anchors[ids] = tuple(z)
            self.update(z, "kernel_anchor", ids)
        return self.anchors[ids]

    def search(self, ids=(), outputs=()):
        state = (ids, outputs)
        if state in self.seen:
            return
        self.charge()
        self.seen.add(state)
        self.stats["states"] += 1
        a = [row for j in ids for row in self.maps[j]]
        if len(ids) == self.r:
            self.stats["full_rank_solves"] += 1
            if ids not in self.inverses:
                self.inverses[ids] = inverse(a)
            x = mv(self.inverses[ids], tuple(z for y in outputs for z in y))
            if any(z.denominator != 1 for z in x):
                self.stats["nonintegral_rejections"] += 1
            elif not any(x):
                self.stats["zero_rejections"] += 1
            elif not self.member(x):
                self.stats["membership_rejections"] += 1
            else:
                x = tuple(map(int, x))
                assert all(mv(self.maps[j], x) == y for j, y in zip(ids, outputs))
                self.update(x, "full_rank_solve", ids)
            return
        anchor = self.anchor(ids)
        for j, aj in enumerate(self.maps):
            if j in ids or len(rref(a + aj, self.d)[1]) != self.n * (len(ids) + 1):
                continue
            bound = sum(z * z for z in mv(aj, anchor)) - 1
            for y in integer_ball(self.n, bound):
                self.charge()
                self.stats["listed_outputs"] += 1
                values = dict(zip(ids, outputs))
                values[j] = y
                new_ids = tuple(sorted(values))
                # Positivity makes this pruning valid for every strict improvement.
                lower = sum(self.weights[h] * sum(z * z for z in values[h]) for h in new_ids)
                if lower < self.best:
                    self.search(new_ids, tuple(values[h] for h in new_ids))

    def solve(self):
        try:
            self.search()
            status = "SOLVED"
        except ResourceLimit:
            status = "RESOURCE_LIMIT"
        return {"status": status, "minimum": self.best if status == "SOLVED" else None,
                "known_witness_energy": self.best, "vector": self.vector,
                "stats": dict(self.stats), "anchors": len(self.anchors),
                "improvements": self.improvements,
                "all_output_lists_completed": status == "SOLVED"}


def positive_definite(a):
    """Exact Schur elimination, used only for the independent brute-force bound."""
    a = [list(map(Q, row)) for row in a]
    for k in range(len(a)):
        if a[k][k] <= 0:
            return False
        for i in range(k + 1, len(a)):
            for j in range(i, len(a)):
                a[j][i] = a[i][j] = a[i][j] - a[i][k] * a[k][j] / a[k][k]
    return True


def replay():
    started = time.monotonic()
    n, r = 4, 2
    one, zero, h = (1, 0, 0, 0), (0, 0, 0, 0), (1, 1, 1, 0)
    rows = [(one, one), (h, zero), (zero, h), (one, zero), (zero, one)]
    basis = [[int(i == j) if i < n else
              -int(i - n == j) if j < n else 2 * int(i == j)
              for j in range(n * r)] for i in range(n * r)]
    solver = RowSearch(n, r, basis, rows, [20, 5, 5, 1, 1])
    kernel_anchor = solver.anchor((0,))
    assert solver.energy(kernel_anchor) == 32
    hinv = (1, 0, -1, 1)
    assert mul(h, hinv) == one
    planted = hinv + tuple(-z for z in hinv)
    assert solver.member(planted) and solver.energy(planted) == 16
    result = solver.solve()
    assert result["status"] == "SOLVED" and result["minimum"] == 16
    assert any(z["reason"] == "full_rank_solve" and z["energy"] == 16
               for z in result["improvements"])
    assert result["stats"]["membership_rejections"] > 0
    # Independent full physical-coordinate ball. q >= 3||x||^2/2 is checked
    # exactly; hence no omitted integer vector can beat the known value 16.
    d = n * r
    gram = [[sum(w * sum(a[k][i] * a[k][j] for k in range(n))
                 for w, a in zip(solver.weights, solver.maps)) for j in range(d)] for i in range(d)]
    assert positive_definite([[gram[i][j] - Q(3, 2) * int(i == j)
                               for j in range(d)] for i in range(d)])
    checked, minimum, minima = 0, None, []
    for x in integer_ball(d, 10):
        if not any(x) or any((x[i] + x[n + i]) % 2 for i in range(n)):
            continue
        checked += 1
        value = solver.energy(x)
        if minimum is None or value < minimum:
            minimum, minima = value, [x]
        elif value == minimum:
            minima.append(x)
    assert minimum == result["minimum"] and result["vector"] in minima
    assert len(minima) == 8
    # A tiny cap must remain inconclusive, even when a valid anchor is known.
    capped = RowSearch(n, r, basis, rows, [20, 5, 5, 1, 1], cap=1).solve()
    assert capped["status"] == "RESOURCE_LIMIT" and capped["minimum"] is None
    # A full field solve may give a genuinely nonintegral vector; reject it.
    fractional = RowSearch(2, 1, [[1, 0], [0, 1]], [((2, 0),)], [1]).solve()
    assert fractional["status"] == "SOLVED" and fractional["minimum"] == 4
    assert fractional["stats"]["nonintegral_rejections"] == 8
    # The parity constraint on just the first coefficient is not stable under X.
    additive = RowSearch(2, 1, [[2, 0], [0, 1]], [((1, 0),)], [1]).solve()
    assert additive["status"] == "SOLVED" and additive["minimum"] == 1
    dense = []
    for degree in (4, 8, 16, 64, 256):
        # Verify the explicit unit inverse and the growing-index example.
        power = pow(3, -1, 2 * degree)
        inv = [0] * degree
        for j in range(power):
            slot = 3 * j
            inv[slot % degree] += (-1) ** (slot // degree)
        hrow = (1, 1, 1) + (0,) * (degree - 3)
        unit = (1,) + (0,) * (degree - 1)
        anchor = (2, -1) + (0,) * (degree - 2)
        assert mul(hrow, inv) == unit
        winner = mul(inv, anchor)
        assert mul(hrow, winner) == anchor
        length = sum(v * v for v in winner)
        support = sum(v != 0 for v in winner)
        assert support >= min(power, 2 * degree - power)
        assert length < 16 * degree
        assert sum(v * v for v in mul(hrow, anchor)) == 7
        dense.append((degree, support, 80 * degree + length))
    return {"status": "PASS", "degree": n, "ring_rank": r,
            "lattice": "{(a,b) in R_4^2 : a+b in 2R_4}",
            "failed_kernel_anchor_energy": 32, "exact_minimum": minimum,
            "minimum_vectors": len(minima), "independent_ball_points": checked,
            "row_search": result, "cap_guard": capped["status"],
            "additive_lattice_minimum": additive["minimum"],
            "dense_family_degree_support_energy": dense,
            "nonintegral_solution_rejections": fractional["stats"]["nonintegral_rejections"],
            "runtime_seconds": round(time.monotonic() - started, 3),
            "scope": "Exact finite row-output search; no uniform bound on its output-list cost."}


if __name__ == "__main__":
    print(json.dumps(replay(), default=lambda x: int(x) if x.denominator == 1 else str(x), indent=2))
