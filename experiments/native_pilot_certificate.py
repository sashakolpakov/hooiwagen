"""Learn an exact positive polynomial identity on an actual prime-lattice slice.

Run with python3 experiments/native_pilot_certificate.py. Only standard library
arithmetic is used. The dynamic program is given digit increments and a finite
state acceptance test. Neither the polynomial nor a candidate denominator is
supplied to the learner.
"""
from fractions import Fraction
from functools import reduce
from itertools import combinations, combinations_with_replacement
from math import comb, gcd, isqrt, lcm


def monomials(dimension, degree):
    return [indices for k in range(degree + 1)
            for indices in combinations_with_replacement(range(dimension), k)]


def evaluate_monomials(values, monomials_):
    from math import prod
    return [prod(values[j] for j in indices) for indices in monomials_]


def primitive(row):
    divisor = reduce(gcd, row, 0)
    if not divisor:
        return list(row)
    if next(x for x in row if x) < 0:
        divisor = -divisor
    return [x // divisor for x in row]


class GreedyBasis:
    """Exact span, retaining the original physical prefix for each new pivot."""

    def __init__(self, monomials_):
        self.monomials = monomials_
        self.rows = {}
        self.records = []

    def add(self, record):
        values, signed_mask = record
        row = evaluate_monomials(values, self.monomials)
        for pivot, other in sorted(self.rows.items()):
            if row[pivot]:
                row = primitive([other[pivot] * a - row[pivot] * b
                                 for a, b in zip(row, other)])
        pivot = next((j for j, value in enumerate(row) if value), None)
        if pivot is not None:
            self.rows[pivot] = primitive(row)
            self.records.append((values, signed_mask))


def rref(rows, columns):
    rows = [list(map(Fraction, row)) for row in rows]
    pivots = []
    for j in range(columns):
        off = len(pivots)
        i = next((i for i in range(off, len(rows)) if rows[i][j]), None)
        if i is None:
            continue
        rows[i], rows[off] = rows[off], rows[i]
        rows[off] = [v / rows[off][j] for v in rows[off]]
        for i in range(len(rows)):
            if i != off and rows[i][j]:
                a = rows[i][j]
                rows[i] = [v - a * w for v, w in zip(rows[i], rows[off])]
        pivots.append(j)
    return rows, pivots


def nullspace(rows, columns):
    echelon, pivots = rref(rows, columns)
    answer = []
    for free in sorted(set(range(columns)) - set(pivots)):
        vector = [Fraction(0)] * columns
        vector[free] = 1
        for i, pivot in enumerate(pivots):
            vector[pivot] = -echelon[i][free]
        answer.append(vector)
    return answer


def solve(rows, rhs, columns):
    augmented = [list(row) + [y] for row, y in zip(rows, rhs)]
    table, pivots = rref(augmented, columns)
    if any(not any(row[:columns]) and row[-1] for row in table):
        return None
    solution = [Fraction(0)] * columns
    for i, pivot in enumerate(pivots):
        solution[pivot] = table[i][-1]
    return solution


def positive_restriction(points, monomials_):
    """Find P vanishing on points with P(0,u,v) nonnegative and nonzero.

    Both pilot coordinates must be strictly positive on the requested slice.
    For this fixed-size replay the rational LP is solved by enumerating basic
    feasible supports. In variable dimension a rational polynomial-time LP
    can solve the same equalities, normalization and nonnegative inequalities.
    """
    evaluations = [evaluate_monomials(point, monomials_) for point in points]
    relations = nullspace(evaluations, len(monomials_))
    if not relations:
        return None
    restricted_indices = [j for j, indices in enumerate(monomials_)
                          if 0 not in indices]
    restricted = [[rel[j] for j in restricted_indices] for rel in relations]
    n = len(restricted_indices)
    equations = nullspace(restricted, n)
    equations.append([1] * n)
    rhs = [0] * (len(equations) - 1) + [1]
    for size in range(1, min(n, len(equations)) + 1):
        for support in combinations(range(n), size):
            cols = [[row[j] for j in support] for row in equations]
            candidate = solve(cols, rhs, len(support))
            if candidate is None or min(candidate) < 0:
                continue
            restricted_coeffs = [0] * n
            for j, v in zip(support, candidate):
                restricted_coeffs[j] = v
            multipliers = solve(list(zip(*restricted)), restricted_coeffs,
                                len(relations))
            assert multipliers is not None
            polynomial = [sum(w * rel[j] for w, rel in zip(multipliers, relations))
                          for j in range(len(monomials_))]
            denominator = lcm(*(Fraction(c).denominator for c in polynomial))
            coeffs = [int(c * denominator) for c in polynomial]
            divisor = reduce(gcd, coeffs, 0)
            coeffs = [c // divisor for c in coeffs]
            assert sum(coeffs[j] for j in restricted_indices) > 0
            assert all(coeffs[j] >= 0 for j in restricted_indices)
            assert all(sum(c * z for c, z in zip(coeffs, row)) == 0
                       for row in evaluations)
            return coeffs
    return None


def learn(weights, support_size, degree):
    """At each site choose 0 or a unit; all used units have a common sign."""
    monomials_ = monomials(3, degree)
    states = {(0, 0, 0): GreedyBasis(monomials_)}
    states[0, 0, 0].add(((0, 0, 0), 0))
    max_records = attempted = 0
    for i, weight in enumerate(weights):
        next_states = {}
        for (used, parities, sign), basis in states.items():
            for digit in (0,) + ((sign,) if sign else (-1, 1)):
                new_used = used + int(digit != 0)
                if new_used > support_size or new_used + len(weights) - i - 1 < support_size:
                    continue
                state = (new_used, parities | ((1 << (i % 2)) if digit else 0),
                         sign or digit)
                if state not in next_states:
                    next_states[state] = GreedyBasis(monomials_)
                for (y, u, v), mask in basis.records:
                    stats = (y + digit * weight,
                             u + (abs(digit) * weight if i % 2 == 0 else 0),
                             v + (abs(digit) * weight if i % 2 else 0))
                    physical = (sign or digit) * (abs(mask) + ((1 << i) if digit else 0))
                    next_states[state].add((stats, physical))
                    attempted += 1
        states = next_states
        max_records = max(max_records, sum(len(b.records) for b in states.values()))
    final = GreedyBasis(monomials_)
    for (used, parities, sign), basis in states.items():
        if used == support_size and parities == 3:
            for record in basis.records:
                final.add(record)
    for (y, u, v), mask in final.records:
        support = [i for i in range(len(weights)) if abs(mask) & (1 << i)]
        assert len(support) == support_size
        assert u == sum(weights[i] for i in support if i % 2 == 0) > 0
        assert v == sum(weights[i] for i in support if i % 2 != 0) > 0
        assert y == (1 if mask > 0 else -1) * (u + v)
    return monomials_, final.records, attempted, max_records


def verify_prime(p):
    # 7 has order p-1. Shown using the full trial-certified factorization of p-1.
    qs = (2, 5, 17, 41, 193, 21523361)
    remaining = p - 1
    for q in qs:
        assert all(q % d for d in range(2, isqrt(q) + 1))
        while remaining % q == 0:
            remaining //= q
        assert gcd(pow(7, (p - 1) // q, p) - 1, p) == 1
    assert remaining == 1 and pow(7, p - 1, p) == 1
    assert pow(3, 32, p) == p - 1


def main():
    p = (3**32 + 1) // 2
    verify_prime(p)
    weights = [pow(3, i, p) for i in range(28)]
    # All positive base-3 support sums are distinct; the two signs also remain
    # distinct modulo p. Both parities occur on the selected slice.
    per_sign = comb(28, 10) - 2 * comb(14, 10)
    assert 2 * sum(weights) < p and min(weights) > 0
    for degree in (1, 2):
        mons, records, attempts, live = learn(weights, 10, degree)
        poly = positive_restriction([x for x, _ in records], mons)
        if degree == 1:
            assert poly is None
        else:
            assert poly is not None
            terms = {'*'.join(('S', 'u', 'v')[i] for i in indices) or '1': c
                     for c, indices in zip(poly, mons) if c}
            assert terms == {'S*S': -1, 'u*u': 1, 'u*v': 2, 'v*v': 1}
            print(f'learned identity = {terms}')
        print(f'degree={degree} final_rank={len(records)}/{len(mons)} '
              f'prefix_trials={attempts} peak_live_records={live} '
              f'NO_certificate={poly is not None}')
    print(f'n=32 p={p} omega=3 cap=10 target=0 distinct_foreign_keys_per_sign={per_sign} '
          f'total_distinct={2 * per_sign}')


if __name__ == '__main__':
    main()
