"""Exact shortest-shell search with signed edges, pins and fractional basis packing.

Run `python3 -B signed_row_basis_search.py` for four independent finite controls.
The API `shortest_shell(G, comparator=None)` takes an ordinary positive rational
Gram. An optional rational SDD comparator must dominate G in Loewner order.
Returns (squared minimum, set of signed integer words, search statistics).
Only SymPy and the Python standard library are required. The finite fallback
and the stopping inequality are proved in SIGNED_ROW_BASIS_SEARCH.md.
"""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from math import isqrt, lcm

import sympy as sp


def rational_matrix(data):
    matrix = sp.Matrix(data)
    if any(entry.is_Rational is not True for entry in matrix):
        raise ValueError("use exact rational matrix entries")
    return matrix


def positive(matrix, strict=False):
    """Rational symmetric Schur elimination, including singular PSD matrices."""
    if matrix.rows != matrix.cols or matrix != matrix.T:
        return False
    while matrix.rows:
        pivot = matrix[0, 0]
        column = matrix[1:, :1]
        if pivot < 0 or (pivot == 0 and (strict or any(column))):
            return False
        matrix = matrix[1:, 1:]
        if pivot:
            matrix -= column * column.T / pivot
    return True


@dataclass(frozen=True)
class Row:
    i: int
    j: int | None
    sign: int
    capacity: Fraction

    def vector(self, dimension):
        values = [0] * dimension
        values[self.i] = 1
        if self.j is not None:
            values[self.j] = self.sign
        return values


def signed_rows(gram, comparator=None):
    if not gram.rows or not positive(gram, strict=True):
        raise ValueError("a nonempty positive definite symmetric Gram is required")
    dimension = gram.rows
    if comparator is None:
        upper = gram.copy()
        for i in range(dimension):
            off = sum(abs(upper[i, j]) for j in range(dimension) if j != i)
            upper[i, i] = max(upper[i, i], off)
    else:
        upper = rational_matrix(comparator)
        if upper.shape != gram.shape or not positive(upper - gram):
            raise ValueError("the comparator must dominate the Gram")
    kappa = 1
    while not positive(kappa * gram - upper):
        kappa *= 2
    rows = []
    for i in range(dimension):
        off = sum(abs(upper[i, j]) for j in range(dimension) if j != i)
        pin = upper[i, i] - off
        if pin < 0:
            raise ValueError("the comparator must be diagonally dominant")
        if pin:
            rows.append(Row(i, None, 0, Fraction(pin) / kappa))
        for j in range(i + 1, dimension):
            entry = upper[i, j]
            if entry:
                rows.append(Row(i, j, 1 if entry > 0 else -1,
                                Fraction(abs(entry)) / kappa))
    return rows, kappa


class SignedRank:
    """Kernel components satisfy x_i = sign_i * x_root, or a forced zero."""

    def __init__(self, dimension):
        self.parent = list(range(dimension))
        self.sign = [1] * dimension
        self.size = [1] * dimension
        self.zero = [False] * dimension

    def find(self, vertex):
        sign = 1
        while self.parent[vertex] != vertex:
            sign *= self.sign[vertex]
            vertex = self.parent[vertex]
        return vertex, sign

    def add(self, row):
        """Return whether imposing this equation increased rational row rank."""
        left, left_sign = self.find(row.i)
        if row.j is None:
            increased = not self.zero[left]
            self.zero[left] = True
            return increased
        right, right_sign = self.find(row.j)
        relation = -row.sign * left_sign * right_sign
        if left == right:
            if relation == 1 or self.zero[left]:
                return False
            self.zero[left] = True
            return True
        if self.zero[left] and self.zero[right]:
            return False
        if self.size[left] < self.size[right]:
            left, right = right, left
        self.parent[right] = left
        self.sign[right] = relation
        self.size[left] += self.size[right]
        self.zero[left] |= self.zero[right]
        return True


def greedy(rows, dimension, order):
    rank = SignedRank(dimension)
    basis = []
    for index in order:
        if rank.add(rows[index]):
            basis.append(index)
            if len(basis) == dimension:
                break
    return tuple(sorted(basis))


def prefix_upper(rows, dimension, order):
    """Each prefix S bounds packing mass by c(outside S)/(D-rank(S))."""
    remaining = sum(row.capacity for row in rows)
    bound = remaining / dimension
    deficit = dimension
    rank = SignedRank(dimension)
    for index in order:
        deficit -= rank.add(rows[index])
        if not deficit:
            break
        remaining -= rows[index].capacity
        bound = min(bound, remaining / deficit)
    return bound


def pack_bases(rows, dimension, incumbent, kappa):
    count = len(rows)
    capacities = [row.capacity for row in rows]
    descending = sorted(range(count), key=lambda i: -capacities[i])
    upper = prefix_upper(rows, dimension, descending)

    # Cheap sparse packing: saturate a row at every iteration, at most E times.
    residual = capacities.copy()
    warm = Counter()
    while True:
        order = sorted((i for i in range(count) if residual[i]),
                       key=lambda i: -residual[i])
        basis = greedy(rows, dimension, order)
        if len(basis) < dimension:
            break
        mass = min(residual[i] for i in basis)
        warm[basis] += mass
        for i in basis:
            residual[i] -= mass
    if sum(warm.values()) * 5 > 4 * upper:
        return warm, "greedy", 0
    if incumbent < 5 * kappa * sum(warm.values()):
        return warm, "incumbent-greedy", 0

    # Balance observed row usage relative to capacity. This is only a bounded
    # warm start. Either exact inequality below certifies a successful return.
    loads = Counter()
    records = Counter()
    for trial in range(1, 1 + max(32, 4 * count**2)):
        costs = [(2 * loads[i] + 1) / capacities[i] for i in range(count)]
        order = sorted(range(count), key=costs.__getitem__)
        upper = min(upper, prefix_upper(rows, dimension, order))
        basis = greedy(rows, dimension, order)
        records[basis] += 1
        loads.update(basis)
        per_occurrence = min(capacities[i] / uses for i, uses in loads.items())
        total = trial * per_occurrence
        if 5 * total > 4 * upper or incumbent < 5 * kappa * total:
            return ({b: repetitions * per_occurrence for b, repetitions in records.items()},
                    "balanced-greedy", 0)

    return finite_packing(rows, dimension, upper)


def finite_packing(rows, dimension, upper):
    """Multiplicative-weights fallback from a certified upper bound on strength."""
    count = len(rows)
    capacities = [row.capacity for row in rows]
    # The prices and tests below are all rational. Check the actual packing
    # every iteration, so easy inputs can finish before the formal horizon.
    theta = upper
    eta = Fraction(1, 1024 * count)
    target_ratio = Fraction(32, 33)
    horizon = 32768 * count * (2 * count - 1).bit_length()
    steps = 0
    while True:
        kept = [i for i in range(count) if capacities[i] * 32 * count >= theta]
        allowances = {i: min(Fraction(1), capacities[i] / theta) for i in kept}
        prices = {i: Fraction(1) for i in kept}
        loads = Counter()
        records = Counter()
        for trial in range(1, horizon + 1):
            steps += 1
            costs = {i: prices[i] / allowances[i] for i in kept}
            basis = greedy(rows, dimension, sorted(kept, key=costs.__getitem__))
            if len(basis) != dimension or sum(costs[i] for i in basis) > sum(prices.values()):
                break
            records[basis] += 1
            for i in basis:
                loads[i] += 1
                prices[i] *= 1 + eta / allowances[i]
            per_occurrence = min(capacities[i] / uses for i, uses in loads.items())
            if trial * per_occurrence >= theta * target_ratio**2:
                packing = {b: repetitions * per_occurrence for b, repetitions in records.items()}
                return packing, "finite-MW", steps
        theta *= target_ratio


def check_packing(rows, dimension, packing):
    loads = Counter()
    for basis, mass in packing.items():
        if mass <= 0 or len(basis) != dimension or greedy(rows, dimension, basis) != basis:
            raise ArithmeticError("invalid packed basis")
        for i in basis:
            loads[i] += mass
    if not packing or any(loads[i] > row.capacity for i, row in enumerate(rows)):
        raise ArithmeticError("invalid capacity budget")


def integer_matrix(matrix):
    denominator = lcm(*(int(entry.q) for entry in matrix))
    return [[int(denominator * entry) for entry in row] for row in matrix.tolist()], denominator


def sparse_readings(dimension, grade):
    """Each signed integer vector at this grade, as sorted (index, value) pairs."""
    stack = [(0, grade, ())]
    while stack:
        start, left, prefix = stack.pop()
        if not left:
            yield prefix
            continue
        for i in range(start, dimension):
            for magnitude in range(1, isqrt(left) + 1):
                remainder = left - magnitude * magnitude
                if remainder and i + 1 == dimension:
                    continue
                for value in (-magnitude, magnitude):
                    stack.append((i + 1, remainder, prefix + ((i, value),)))


def shortest_shell(gram, comparator=None):
    gram = rational_matrix(gram)
    dimension = gram.rows
    rows, kappa = signed_rows(gram, comparator)
    packing, method, steps = pack_bases(rows, dimension, min(gram.diagonal()), kappa)
    check_packing(rows, dimension, packing)
    mass = sum(packing.values())
    inverses = []
    for basis in sorted(packing):
        matrix = sp.Matrix([rows[i].vector(dimension) for i in basis])
        inv, denominator = integer_matrix(matrix.inv())
        inverses.append((inv, denominator))
    integer_gram, gram_denominator = integer_matrix(gram)
    best = min(integer_gram[i][i] for i in range(dimension))
    shell = set()
    for i in range(dimension):
        if integer_gram[i][i] == best:
            for sign in (-1, 1):
                shell.add(tuple(sign if i == j else 0 for j in range(dimension)))
    grade = 0
    tested = rejected = 0
    while best >= (grade + 1) * mass * gram_denominator:
        grade += 1
        for reading in sparse_readings(dimension, grade):
            for inverse, divisor in inverses:
                tested += 1
                numerator = [sum(row[j] * value for j, value in reading) for row in inverse]
                if any(x % divisor for x in numerator):
                    rejected += 1
                    continue
                x = tuple(v // divisor for v in numerator)
                energy = sum(x[i] * sum(a * b for a, b in zip(row, x))
                             for i, row in enumerate(integer_gram))
                if energy < best:
                    best, shell = energy, set()
                if energy == best:
                    shell.add(x)
    stats = dict(kappa=kappa, rows=len(rows), bases=len(packing), mass=mass,
                 method=method, mw_steps=steps, grade=grade,
                 tested=tested, fractional=rejected)
    return Fraction(best, gram_denominator), shell, stats


def negacyclic(n):
    shift = sp.zeros(n)
    for i in range(n - 1):
        shift[i + 1, i] = 1
    shift[0, n - 1] = -1
    return shift


def run_controls():
    n = 4
    shift = negacyclic(n)
    identity = sp.eye(n)
    a = identity.row_join(-identity)
    b = identity.row_join(-shift)
    marked = 5 * a.T * a + b.T * b + sp.eye(2 * n)
    mark = sp.diag(shift, shift)
    assert mark.T * marked * mark == marked and mark**n == -sp.eye(2 * n)
    # q >= coefficient squared norm, so truncating the 8D integer cube at
    # coefficient norm seven is a separate, complete reference calculation.
    grades = Counter()
    expected = set()
    for x in product(range(-2, 3), repeat=2*n):
        coeff = sum(t*t for t in x)
        if coeff > 7:
            continue
        u, v = x[:n], x[n:]
        shifted = (-v[-1],) + v[:-1]
        cost = coeff + 5 * sum((s-t)**2 for s, t in zip(u, v))
        cost += sum((s-t)**2 for s, t in zip(u, shifted))
        if cost <= 7:
            grades[cost] += 1
        if cost == 4:
            expected.add(x)
    assert grades == {0: 1, 4: 8, 6: 8, 7: 16}
    assert all(x[:n] == x[n:] and sum(t*t for t in x[:n]) == 1 for x in expected)
    cases = [("signed two-track", marked, 4, expected)]

    original = 3 * identity - shift - shift.T
    # In the original chart q=||x||²+||(1-J)x||²; the second term is
    # nonzero with even coefficient sum, hence at least two. Only axes tie.
    for j, label in [(1, "adjacent unary shear"), (2, "non-SDD unary shear")]:
        shear = identity.copy()
        shear[0, j] = 1
        g = shear.T * original * shear
        jmark = shear.inv() * shift * shear
        assert jmark.T * g * jmark == g and jmark**n == -identity
        unit_words = {tuple(sign * int(t) for t in shear.inv()[:, i])
                      for i in range(n) for sign in (-1, 1)}
        cases.append((label, g, 3, unit_words))

    triangle = sp.Matrix([[1, -1, 0], [0, 1, -1], [1, 0, 1]])
    sharp = triangle.T * sp.diag(9, 9, 1) * triangle
    # Through 4, both weight-nine differences must vanish.
    cases.append(("sharp frustrated triangle", sharp, 4, {(-1,)*3, (1,)*3}))
    for label, gram, minimum, target in cases:
        value, shell, stats = shortest_shell(gram)
        assert value == minimum and shell == target, (label, value, shell)
        assert label != "non-SDD unary shear" or stats["kappa"] > 1
        print(f"{label}: minimum={value}, signed shell={len(shell)}, "
              + ", ".join(f"{key}={val}" for key, val in stats.items()))
    print("independent signed two-track energies through 7:", dict(sorted(grades.items())))
    # Exercise the finite fallback independently even when a warm start wins.
    rows, _ = signed_rows(cases[1][1])
    order = sorted(range(len(rows)), key=lambda i: -rows[i].capacity)
    upper = prefix_upper(rows, n, order)
    pack, method, steps = finite_packing(rows, n, upper)
    check_packing(rows, n, pack)
    print(f"adjacent shear fallback control: method={method}, steps={steps}, "
          f"mass={sum(pack.values())}, certified upper={upper}")


if __name__ == "__main__":
    run_controls()
