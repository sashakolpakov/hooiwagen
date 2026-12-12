"""Exact raw-score targets on a dyadic coefficient tree. Requires python-flint.

The solver uses independent attained feature rows, integer polynomial roots and
recursive target queries. Exhaustive enumeration appears only in the replay
audit, after the solver has independently produced its witnesses and counts.
"""

from collections import Counter
from dataclasses import dataclass
from functools import cache
from math import gcd, isqrt
from random import Random

from flint import fmpz_mat, fmpz_poly


@dataclass(frozen=True)
class Features:
    degree: int
    periods: tuple

    def __post_init__(self):
        if self.degree < 0 or any(m < 1 for m in self.periods):
            raise ValueError("nonnegative degree and positive periods required")

    @cache
    def row(self, score):
        values = [score**j for j in range(self.degree + 1)]
        for period in self.periods:
            residue = score % period
            for c in range(period):
                values.extend((1, score) if c == residue else (0, 0))
        return tuple(values)

    def representatives(self, scores):
        scores = tuple(dict.fromkeys(scores))
        if not scores:
            return ()
        matrix = fmpz_mat([self.row(y) for y in scores]).transpose()
        reduced, _, rank = matrix.rref()
        pivots = [next(j for j in range(matrix.ncols()) if reduced[i, j])
                  for i in range(rank)]
        return tuple(scores[j] for j in pivots)

    @cache
    def annihilator(self, scores):
        matrix = fmpz_mat([self.row(y) for y in scores])
        basis, rank = matrix.nullspace()
        return tuple(tuple(int(basis[i, j]) for j in range(rank))
                     for i in range(basis.nrows()))

    @cache
    def projected_gcd(self, left, reflected_right):
        """Primitive monic-up-to-leading-coefficient GCD, or None at full raw rank."""
        left_null = self.annihilator(left)
        right_null = self.annihilator(reflected_right)
        columns = fmpz_mat([a + b for a, b in zip(left_null, right_null)])
        if not columns.ncols():
            return None
        raw_dimension = self.degree + 1
        rows = columns.tolist()
        raw = fmpz_mat(rows[:raw_dimension])
        if self.periods:
            kernel, rank = fmpz_mat(rows[raw_dimension:]).nullspace()
            coefficients = raw * kernel
        else:
            coefficients, rank = raw, raw.ncols()
        answer = fmpz_poly([])
        for j in range(rank):
            coeff = [int(coefficients[i, j]) for i in range(raw_dimension)]
            divisor = gcd(*coeff)
            if divisor:
                answer = answer.gcd(fmpz_poly([x // divisor for x in coeff]))
        return answer if answer else None

    def contains(self, scores, y):
        """Exact feature-row membership, used only by the small interval audit."""
        row = self.row(y)
        return all(sum(a * b for a, b in zip(row, column)) == 0
                   for column in zip(*self.annihilator(scores)))


class Node:
    def __init__(self, weights, cap, features):
        self.weights = weights
        self.reps = []
        self.maximum = []
        if len(weights) == 1:
            for e in range(cap + 1):
                d = isqrt(e)
                digits = {-d, d} if d*d == e else set()
                self.reps.append(features.representatives(sorted(weights[0]*v for v in digits)))
                self.maximum.append(abs(weights[0])*d if digits else None)
            return
        self.left = Node(weights[::2], cap, features)
        self.right = Node(weights[1::2], cap, features)
        for e in range(cap + 1):
            scores = []
            maximum = None
            for i in range(e + 1):
                j = e - i
                lmax, rmax = self.left.maximum[i], self.right.maximum[j]
                if lmax is None or rmax is None:
                    continue
                bound = lmax + rmax
                maximum = bound if maximum is None else max(maximum, bound)
                scores.extend(a+b for a in self.left.reps[i] for b in self.right.reps[j])
            self.reps.append(features.representatives(scores))
            self.maximum.append(maximum)


@dataclass(frozen=True)
class Result:
    count: int = 0
    witness: tuple | None = None
    complete: bool = True


def accumulate(terms):
    count, witness, complete = 0, None, True
    for item in terms:
        count += item.count
        if witness is None:
            witness = item.witness
        complete = complete and item.complete
    return Result(count, witness, complete)


class TargetSolver:
    def __init__(self, weights, cap, features):
        if len(weights) < 2 or len(weights) & (len(weights)-1) or cap < 0:
            raise ValueError("use a dyadic row of length at least two and a nonnegative cap")
        self.cap = cap
        self.features = features
        self.root = Node(tuple(weights), cap, features)
        self.work = Counter()

    @cache
    def target(self, node, e, total):
        self.work["child targets"] += 1
        maximum = node.maximum[e]
        if maximum is None or abs(total) > maximum:
            return Result()
        if len(node.weights) == 1:
            d = isqrt(e)
            digits = sorted(v for v in {-d, d} if v*v == e and node.weights[0]*v == total)
            return Result(len(digits), (digits[0],) if digits else None)
        return accumulate(self.join(node, i, e-i, total) for i in range(e + 1))

    def join(self, node, i, j, total):
        left, right = node.left, node.right
        lmax, rmax = left.maximum[i], right.maximum[j]
        if lmax is None or rmax is None or abs(total) > lmax + rmax:
            return Result()
        at_root = node is self.root
        self.work["joins"] += 1
        if at_root:
            self.work["root joins"] += 1
        lo, hi = max(-lmax, total-rmax), min(lmax, total+rmax)
        reflected = tuple(total-y for y in right.reps[j])
        polynomial = self.features.projected_gcd(left.reps[i], reflected)
        if polynomial is None:
            self.work["full raw rank"] += 1
            return Result(complete=False)
        roots = [int(z) for z, _ in polynomial.roots() if lo <= z <= hi]
        if at_root:
            self.work["root keys"] += len(roots)
        terms = []
        for y in roots:
            a = self.target(left, i, y)
            if a.complete and not a.count:
                continue
            b = self.target(right, j, total-y)
            if b.complete and not b.count:
                continue
            count, witness = a.count*b.count, None
            if count:
                witness = tuple(v for pair in zip(a.witness, b.witness) for v in pair)
            terms.append(Result(count, witness, a.complete and b.complete))
        return accumulate(terms)

    def shell(self, e, modulus):
        if not 0 < e <= self.cap or modulus < 1:
            raise ValueError("positive shell within cap and a positive modulus required")

        def branches():
            for i in range(e + 1):
                j = e-i
                lmax, rmax = self.root.left.maximum[i], self.root.right.maximum[j]
                if lmax is None or rmax is None:
                    continue
                maximum = lmax + rmax
                last = maximum // modulus
                for carry in range(-last, last + 1):
                    yield self.join(self.root, i, j, carry * modulus)

        result = accumulate(branches())
        if result.witness is not None:
            x = result.witness
            assert len(x) == len(self.root.weights) and sum(v*v for v in x) == e
            assert sum(v*w for v, w in zip(x, self.root.weights)) % modulus == 0
        return result


def brute_words(dimension, remaining):
    if not dimension:
        yield ()
        return
    limit = isqrt(remaining)
    for digit in range(-limit, limit + 1):
        for suffix in brute_words(dimension-1, remaining-digit*digit):
            yield (digit, *suffix)


def brute_counts(weights, cap, modulus):
    return Counter(sum(v*v for v in word) for word in brute_words(len(weights), cap)
                   if sum(w*v for w, v in zip(weights, word)) % modulus == 0)


def strict_test(weights):
    total, i, j = -113, 2, 3
    survivors = []
    for periods in ((7,), (23,), (7, 23)):
        feature = Features(2, periods)
        solver = TargetSolver(weights, i+j, feature)
        l, r = solver.root.left, solver.root.right
        left = l.reps[i]
        right = tuple(total-y for y in r.reps[j])
        lo = max(-l.maximum[i], total-r.maximum[j])
        hi = min(l.maximum[i], total+r.maximum[j])
        # Only the fixture audit sweeps this interval for the single-period controls.
        accepted = {y for y in range(lo, hi+1)
                    if feature.contains(left, y) and feature.contains(right, y)}
        survivors.append(accepted)
        poly = feature.projected_gcd(left, right)
        print(f"periods={periods} representatives=({len(left)}, {len(right)}) "
              f"accepted={len(accepted)} projected_gcd={poly}")
        if len(periods) == 1:
            assert poly is None
        else:
            assert poly == fmpz_poly([-17, 1])
            result = solver.join(solver.root, i, j, total)
            assert result.complete and result.count == 1
            assert sum(w*v for w,v in zip(weights, result.witness)) == total
            assert sum(v*v for v in result.witness) == i+j
            print("balanced carry witness", result.witness)
    assert survivors[0] & survivors[1] == {10, 17} and survivors[2] == {17}


def replay():
    p, omega, n, cap = 113, 35, 8, 5
    assert pow(omega, n, p) == p-1
    weights = tuple((pow(omega, i, p)+p//2) % p-p//2 for i in range(n))
    solver = TargetSolver(weights, cap, Features(6, (13, 17)))
    counts = []
    for e in range(1, cap+1):
        previous = solver.work.copy()
        result = solver.shell(e, p)
        fresh = solver.work-previous
        assert result.complete
        counts.append(result.count)
        print(f"shell={e} root_branches={fresh['root joins']} named_keys={fresh['root keys']} "
              f"count={result.count} witness={result.witness}")
    print("full scan", dict(solver.work))
    assert solver.work["root joins"] == 42 and solver.work["root keys"] == 32
    assert counts == [0, 0, 0, 0, 32]
    strict_test(weights)
    truth = brute_counts(weights, cap, p)
    assert counts == [truth[e] for e in range(1, cap+1)]

    rng = Random(55031)
    incomplete = checked = 0
    for _ in range(6):
        # Zero coefficients and a composite modulus exercise coincident leaf labels.
        row = tuple(rng.randrange(-12, 13) for _ in range(4))
        modulus = rng.randrange(5, 16)
        truth = brute_counts(row, 5, modulus)
        for feature in (Features(0, (2,)), Features(6, ()), Features(3, (3, 5))):
            solver = TargetSolver(row, 5, feature)
            for e in range(1, 6):
                result = solver.shell(e, modulus)
                assert result.count <= truth[e] and (not result.complete or result.count == truth[e])
                incomplete += not result.complete
                checked += 1
    assert incomplete
    print(f"regression shells={checked} inconclusive={incomplete}")


if __name__ == "__main__":
    replay()
