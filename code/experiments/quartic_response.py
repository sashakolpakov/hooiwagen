"""Exact compact affine-CVP responses for free quartic rank-one metrics.

Preprocess a rational G(c,a), c>sqrt(2)|a|, by the previously proved quartic
unit reduction. Each rational target, with optional coefficient-sum parity,
then needs a fixed 5^4 candidates. All arithmetic/comparisons are rational.
This is a response evaluator, not a growing-degree optimization algorithm.
Supplied orthogonal sums of quartic blocks are handled in time linear in the
number of blocks, using a two-state dynamic program for one global parity.

Why 5^4 covers every minimizer: K=T+T^t has K^2=2I, so
||7Kx +/- 10x||^2 + 2||x||^2 = 200||x||^2 +/- 140<x,Kx>.
Thus ell||x||^2 <= q(x) <= upper||x||^2 for
ell=c-10|a|/7 > 0 and upper=c+10|a|/7 <= 6ell. Either parity
coset has a point within Euclidean distance 1 of any target: if rounding has
the wrong parity, flip its coordinate of largest error toward the target;
the squared error is <=4s^2+1-2s<=1, 0<=s<=1/2. Every nearest point
therefore has squared Euclidean error <=6. An offset of magnitude >=3
from coordinate rounding would instead have squared error >=25/4>6.

Run this file for independent exact LDL sphere-enumeration checks, including
both parity cosets, ties, rational affine targets, and large Pell metrics.
"""
from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from math import isqrt, lcm, prod
from pathlib import Path
import hashlib
import json
import random
import time

from arithmetic_descent import quartic_gram, quartic_svp
from box_union import apply, energy, identity, matmul, transpose
from ramified_filtration import shift


OFFSETS = tuple(product(range(-2, 3), repeat=4))


def inverse_exact(matrix):
    """Gauss-Jordan inverse; also used to verify unimodularity, not assume it."""
    n = len(matrix)
    rows = [[Fraction(x) for x in row] + [Fraction(i == j) for j in range(n)]
            for i, row in enumerate(matrix)]
    for j in range(n):
        pivot = next(i for i in range(j, n) if rows[i][j])
        rows[j], rows[pivot] = rows[pivot], rows[j]
        divisor = rows[j][j]
        rows[j] = [x / divisor for x in rows[j]]
        for i in range(n):
            if i != j:
                multiple = rows[i][j]
                rows[i] = [a - multiple * b for a, b in zip(rows[i], rows[j])]
    return tuple(tuple(row[n:]) for row in rows)


def half_up(x):
    x = Fraction(x)
    return (2 * x.numerator + x.denominator) // (2 * x.denominator)


def centered_target(target):
    base = tuple(half_up(x) for x in target)
    residual = tuple(Fraction(x) - z for x, z in zip(target, base))
    assert all(abs(x) <= Fraction(1, 2) for x in residual)
    return base, residual


def parity_rounding(residual, parity):
    """A point of either D4 parity at squared Euclidean distance at most 1."""
    point = [0] * 4
    if parity == 1:
        i = max(range(4), key=lambda j: abs(residual[j]))
        point[i] = 1 if residual[i] >= 0 else -1
    assert parity is None or sum(point) % 2 == parity
    assert sum((Fraction(z) - x) ** 2 for z, x in zip(point, residual)) <= 1
    return tuple(point)


@dataclass(frozen=True)
class Response:
    value: Fraction
    vector: tuple
    reduced_vector: tuple
    minimizer_count: int
    candidates: int = 625


class QuarticResponse:
    """Metric preprocessing is shared by every subsequent affine target."""

    def __init__(self, c, a):
        self.c, self.a = Fraction(c), Fraction(a)
        if not (self.c > 0 and self.c * self.c > 2 * self.a * self.a):
            raise ValueError("G(c,a) must be positive definite")
        denominator = lcm(self.c.denominator, self.a.denominator)
        ci, ai = int(self.c * denominator), int(self.a * denominator)
        vector, self.reduction = quartic_svp(ci, ai)
        # A cyclotomic multiplication matrix is determined by its first column.
        columns = [vector]
        for _ in range(3):
            columns.append(shift(columns[-1], 4))
        self.unit = tuple(tuple(columns[j][i] for j in range(4)) for i in range(4))
        inverse = inverse_exact(self.unit)
        assert all(x.denominator == 1 for row in inverse for x in row)
        self.inverse = tuple(tuple(int(x) for x in row) for row in inverse)
        assert matmul(self.unit, self.inverse) == identity(4)
        assert matmul(self.inverse, self.unit) == identity(4)
        self.gram = quartic_gram(self.c, self.a)
        self.reduced_c = Fraction(self.reduction["lambda1_squared"], denominator)
        self.reduced_a = Fraction(self.reduction["terminal_off_diagonal"], denominator)
        self.reduced_gram = quartic_gram(self.reduced_c, self.reduced_a)
        assert matmul(transpose(self.unit), matmul(self.gram, self.unit)) == self.reduced_gram
        assert self.reduced_c >= 2 * abs(self.reduced_a)
        self.spectral_lower = self.reduced_c - Fraction(10, 7) * abs(self.reduced_a)
        self.spectral_upper = self.reduced_c + Fraction(10, 7) * abs(self.reduced_a)
        assert self.spectral_lower > 0
        assert self.spectral_upper <= 6 * self.spectral_lower
        # A unit has nonzero residue in R/(1-X)=F2; verify the actual matrices.
        assert all(sum(row[j] for row in self.unit) % 2 == 1 for j in range(4))
        assert all(sum(row[j] for row in self.inverse) % 2 == 1 for j in range(4))

    def evaluate(self, target, parity=None):
        if len(target) != 4 or parity not in (None, 0, 1):
            raise ValueError("target must have four coordinates; parity is None, 0 or 1")
        target = tuple(Fraction(x) for x in target)
        transformed = apply(self.inverse, target)
        base, residual = centered_target(transformed)
        residual_parity = None if parity is None else (parity - sum(base)) % 2
        # Integer common numerators avoid repeatedly expanding large Fractions.
        den = lcm(*(x.denominator for x in residual))
        numerators = tuple(int(x * den) for x in residual)
        metric_den = lcm(self.reduced_c.denominator, self.reduced_a.denominator)
        ci, ai = int(self.reduced_c * metric_den), int(self.reduced_a * metric_den)
        best, minimizers = None, []
        for offset in OFFSETS:
            if residual_parity is not None and sum(offset) % 2 != residual_parity:
                continue
            e = tuple(den * z - x for z, x in zip(offset, numerators))
            numerator = ci * sum(x * x for x in e) + 2 * ai * (
                e[0] * e[1] + e[1] * e[2] + e[2] * e[3] - e[0] * e[3])
            if best is None or numerator < best:
                best, minimizers = numerator, [offset]
            elif numerator == best:
                minimizers.append(offset)
        reduced_vector = tuple(a + b for a, b in zip(base, min(minimizers)))
        vector = apply(self.unit, reduced_vector)
        value = Fraction(best, metric_den * den * den)
        assert parity is None or sum(vector) % 2 == parity
        assert energy(self.gram, tuple(z - t for z, t in zip(vector, target))) == value
        return Response(value, vector, reduced_vector, len(minimizers))

    def affine_response(self, b, linear, offset=(0, 0, 0, 0), schur=None, parity=None):
        """Evaluate b^T S b + dist_G(linear*b+offset, selected childcoset)^2."""
        if len(linear) != 4 or len(offset) != 4 or any(len(row) != len(b) for row in linear):
            raise ValueError("affine map must have four rows and len(b) columns")
        if schur is not None and (len(schur) != len(b) or any(len(row) != len(b) for row in schur)):
            raise ValueError("Schur metric must be a square len(b)-by-len(b) matrix")
        target = tuple(sum(Fraction(a) * x for a, x in zip(row, b)) + Fraction(t)
                       for row, t in zip(linear, offset))
        answer = self.evaluate(target, parity)
        return (answer.value + (energy(schur, b) if schur is not None else 0), answer)


class QuarticSumResponse:
    """Exact responses for supplied orthogonal quartic blocks and one parity.

    ``indices[j]`` lists the four ambient coefficient indices of block j.
    If omitted, blocks occupy consecutive groups of four. Metric coefficients
    may vary between blocks; preprocessing is shared by all later targets.
    Each query uses two 625-candidate local responses per block and a two-state
    parity DP. Backtracking recovers a full integral minimizer. On ties the
    exact total number of minimizers is accumulated, without enumerating them.
    """

    def __init__(self, blocks, indices=None):
        self.blocks = tuple(block if isinstance(block, QuarticResponse) else QuarticResponse(*block)
                            for block in blocks)
        if not self.blocks:
            raise ValueError("at least one quartic block is required")
        self.dimension = 4 * len(self.blocks)
        self.indices = tuple(tuple(group) for group in (indices if indices is not None else
                             (range(4 * j, 4 * j + 4) for j in range(len(self.blocks)))))
        if (len(self.indices) != len(self.blocks) or any(len(group) != 4 for group in self.indices)
                or sorted(i for group in self.indices for i in group) != list(range(self.dimension))):
            raise ValueError("indices must partition all ambient coordinates into quartic groups")

    def metric_energy(self, vector):
        if len(vector) != self.dimension:
            raise ValueError("vector dimension does not match the quartic sum")
        return sum(energy(block.gram, tuple(vector[i] for i in group))
                   for block, group in zip(self.blocks, self.indices))

    def evaluate(self, target, parity=None):
        if len(target) != self.dimension or parity not in (None, 0, 1):
            raise ValueError("target dimension or parity does not match the quartic sum")
        target = tuple(Fraction(x) for x in target)
        local = tuple(tuple(block.evaluate(tuple(target[i] for i in group), p) for p in (0, 1))
                      for block, group in zip(self.blocks, self.indices))
        # A state is (optimal prefix energy, number of optimal prefix vectors).
        states = [(Fraction(0), 1), None]
        predecessors = []
        for answers in local:
            next_states, back = [None, None], [None, None]
            for previous_parity, state in enumerate(states):
                if state is None:
                    continue
                previous_value, previous_count = state
                for block_parity, answer in enumerate(answers):
                    combined_parity = previous_parity ^ block_parity
                    value = previous_value + answer.value
                    count = previous_count * answer.minimizer_count
                    old = next_states[combined_parity]
                    if old is None or value < old[0]:
                        next_states[combined_parity] = (value, count)
                        back[combined_parity] = (previous_parity, block_parity)
                    elif value == old[0]:
                        next_states[combined_parity] = (value, old[1] + count)
            states = next_states
            predecessors.append(back)
        if parity is None:
            chosen_parity = min((0, 1), key=lambda p: (states[p][0], p))
            value = states[chosen_parity][0]
            count = sum(state[1] for state in states if state[0] == value)
        else:
            chosen_parity = parity
            value, count = states[parity]
        allocation, current = [None] * len(self.blocks), chosen_parity
        for j in range(len(self.blocks) - 1, -1, -1):
            current, allocation[j] = predecessors[j][current]
        assert current == 0
        vector, reduced = [0] * self.dimension, [0] * self.dimension
        for answers, block_parity, group in zip(local, allocation, self.indices):
            answer = answers[block_parity]
            for i, z, w in zip(group, answer.vector, answer.reduced_vector):
                vector[i], reduced[i] = z, w
        vector, reduced = tuple(vector), tuple(reduced)
        assert parity is None or sum(vector) % 2 == parity
        assert self.metric_energy(tuple(z - t for z, t in zip(vector, target))) == value
        return Response(value, vector, reduced, count, candidates=1250 * len(self.blocks))

    def affine_response(self, b, linear, offset=None, schur=None, parity=None):
        """Evaluate the Schur response in the supplied ambient coordinates."""
        offset = (0,) * self.dimension if offset is None else offset
        if (len(linear) != self.dimension or len(offset) != self.dimension
                or any(len(row) != len(b) for row in linear)):
            raise ValueError("affine map dimensions do not match the quartic sum")
        if schur is not None and (len(schur) != len(b) or any(len(row) != len(b) for row in schur)):
            raise ValueError("Schur metric must be a square len(b)-by-len(b) matrix")
        target = tuple(sum(Fraction(a) * x for a, x in zip(row, b)) + Fraction(t)
                       for row, t in zip(linear, offset))
        answer = self.evaluate(target, parity)
        return answer.value + (energy(schur, b) if schur is not None else 0), answer


def exact_ldl(gram):
    n = len(gram)
    lower = [[Fraction(i == j) for j in range(n)] for i in range(n)]
    diagonal = []
    for j in range(n):
        diagonal.append(gram[j][j] - sum(lower[j][k] ** 2 * diagonal[k] for k in range(j)))
        assert diagonal[j] > 0
        for i in range(j + 1, n):
            lower[i][j] = (gram[i][j] - sum(lower[i][k] * lower[j][k] * diagonal[k]
                                           for k in range(j))) / diagonal[j]
    assert matmul(lower, matmul(tuple(tuple(diagonal[i] if i == j else 0 for j in range(n))
                                      for i in range(n)), transpose(lower))) == gram
    return lower, diagonal


def independent_sphere(oracle, target, parity):
    """Exact generic LDL enumeration; no 625 bound or candidate list is used."""
    transformed = apply(oracle.inverse, target)
    base, residual = centered_target(transformed)
    rp = None if parity is None else (parity - sum(base)) % 2
    seed = parity_rounding(residual, rp)
    gram = oracle.reduced_gram
    best = energy(gram, tuple(z - t for z, t in zip(seed, residual)))
    lower, diagonal = exact_ldl(gram)
    point, minimizers, visited = [0] * 4, set(), 0

    def visit(i, spent):
        nonlocal best, minimizers, visited
        if i < 0:
            visited += 1
            if rp is not None and sum(point) % 2 != rp:
                return
            if spent < best:
                best, minimizers = spent, set()
            if spent == best:
                minimizers.add(tuple(point))
            return
        center = residual[i] - sum(lower[j][i] * (point[j] - residual[j])
                                   for j in range(i + 1, 4))
        radius_squared = (best - spent) / diagonal[i]
        if radius_squared < 0:
            return
        # A safe integral enclosing interval; each branch is then pruned exactly.
        radius = isqrt(radius_squared.numerator // radius_squared.denominator) + 1
        floor_center = center.numerator // center.denominator
        for z in range(floor_center - radius, floor_center + radius + 2):
            new_spent = spent + diagonal[i] * (z - center) ** 2
            if new_spent <= best:
                point[i] = z
                visit(i - 1, new_spent)

    visit(3, Fraction(0))
    assert minimizers
    return best, minimizers, visited


def rational_record(value):
    value = Fraction(value)
    return [value.numerator, value.denominator]


def exhaustive_parity_allocations(local, parity):
    """Independent 2^k allocation check; entries are exact (value,count) pairs."""
    best, count, winning_allocations = None, 0, 0
    for allocation in product((0, 1), repeat=len(local)):
        if parity is not None and sum(allocation) % 2 != parity:
            continue
        value = sum(answers[p][0] for answers, p in zip(local, allocation))
        multiplicity = prod(answers[p][1] for answers, p in zip(local, allocation))
        if best is None or value < best:
            best, count, winning_allocations = value, multiplicity, 1
        elif value == best:
            count += multiplicity
            winning_allocations += 1
    return best, count, winning_allocations


def independent_local_values(oracle, target):
    """Use the generic local sphere enumerator, rather than the response DP."""
    local = []
    for block, group in zip(oracle.blocks, oracle.indices):
        answers = []
        for parity in (0, 1):
            value, minima, _ = independent_sphere(block, tuple(target[i] for i in group), parity)
            answers.append((value, len(minima)))
        local.append(tuple(answers))
    return tuple(local)


def quartic_sum_checks(rng):
    """Growing dimensions, large unit transports, and global-parity ties."""
    records = []
    for k in (2, 4, 8):
        identity_oracle = QuarticSumResponse([(1, 0)] * k)
        mixed_blocks = []
        for j in range(k):
            c, a = ((1, 0), (2, 1), (5, 2), (7, -3))[j % 4]
            for _ in range((2048, 8, 64, 512)[j % 4]):
                c, a = 3 * c + 4 * a, 2 * c + 3 * a
            mixed_blocks.append((c, a))
        mixed_oracle = QuarticSumResponse(mixed_blocks)
        random_target = lambda: tuple(Fraction(rng.randint(-70, 70), rng.randint(1, 17))
                                      for _ in range(4 * k))
        transported = tuple(x for block in mixed_oracle.blocks
                            for x in apply(block.unit, (Fraction(1, 2), Fraction(2, 3),
                                                         Fraction(-4, 5), Fraction(8, 7))))
        cases = [(identity_oracle, "identity", "half_integer", (Fraction(1, 2),) * (4 * k)),
                 (identity_oracle, "identity", "origin", (Fraction(0),) * (4 * k)),
                 (identity_oracle, "identity", "rational", random_target()),
                 (mixed_oracle, "mixed_pell", "rational", random_target()),
                 (mixed_oracle, "mixed_pell", "transported_rational", transported)]
        for oracle, family, target_kind, target in cases:
            local = independent_local_values(oracle, target)
            for parity in (None, 0, 1):
                answer = oracle.evaluate(target, parity)
                expected, count, allocations = exhaustive_parity_allocations(local, parity)
                assert answer.value == expected and answer.minimizer_count == count
                assert answer.candidates == 1250 * k
                if family == "identity" and target_kind == "half_integer":
                    assert answer.value == k
                    assert count == 2 ** (4 * k - (parity is not None))
                if family == "identity" and target_kind == "origin":
                    assert answer.value == (parity == 1)
                    assert count == (8 * k if parity == 1 else 1)
                records.append({"blocks": k, "dimension": 4 * k,
                                "metric_family": family, "target_kind": target_kind,
                                "parity": parity, "minimum": rational_record(answer.value),
                                "minimizer_count": count, "winning_parity_allocations": allocations,
                                "candidate_loop_count": answer.candidates,
                                "independent_local_sphere_and_exhaustive_allocation_match": True})
    return records


def degree_eight_parent_checks():
    """Dense free degree-eight parents, actual Schur signs and primitive parity."""
    from scalar_schur import shift_matrix, power
    from exact_svp import ldl
    j = shift_matrix(8)
    g = [[13 * int(i == k) for k in range(8)] for i in range(8)]
    for lag, weight in ((1, 2), (2, 3), (3, 1)):
        v = power(j, lag)
        for i in range(8):
            for k in range(8):
                g[i][k] += weight * (v[i][k] + v[k][i])
    g = tuple(map(tuple, g))
    ldl(g)
    even, odd = tuple(range(0, 8, 2)), tuple(range(1, 8, 2))
    block = lambda rows, cols: tuple(tuple(g[i][k] for k in cols) for i in rows)
    a, c, d = block(even, even), block(even, odd), block(odd, odd)
    assert a == d == quartic_gram(13, 3)
    inv_a = inverse_exact(a)
    inv_ac = matmul(inv_a, c)
    linear = tuple(tuple(-z for z in row) for row in inv_ac)
    correction = matmul(transpose(c), inv_ac)
    schur = tuple(tuple(d[i][k] - correction[i][k] for k in range(4)) for i in range(4))
    ldl(schur)
    oracle = QuarticResponse(13, 3)
    checked = 0
    for boundary in ((0, 0, 0, 0), (1, -2, 3, -1), (10 ** 30 + 1, 0, -10 ** 30, 2)):
        target = apply(linear, boundary)
        for parent_parity in (0, 1):
            child_parity = (parent_parity - sum(boundary)) % 2
            value, answer = oracle.affine_response(boundary, linear, schur=schur,
                                                    parity=child_parity)
            x = tuple(z for pair in zip(answer.vector, boundary) for z in pair)
            assert sum(x) % 2 == parent_parity
            assert energy(g, x) == value and value.denominator == 1
            expected, _, _ = independent_sphere(oracle, target, child_parity)
            assert value == energy(schur, boundary) + expected
            checked += 1
    return checked


def degree_sixteen_parent_checks():
    """An actual free degree16 parent with dense cross-block coupling.

    Its degree8 child coefficient metric has two interleaved orthogonal
    quartic copies. Only the child is optimized; the exterior b is supplied.
    """
    from scalar_schur import shift_matrix, power
    from exact_svp import ldl
    j = shift_matrix(16)
    g = [[23 * int(i == h) for h in range(16)] for i in range(16)]
    for lag, weight in ((4, 3), (1, 2), (3, 1), (5, 1), (7, 1)):
        matrix = power(j, lag)
        for i in range(16):
            for h in range(16):
                g[i][h] += weight * (matrix[i][h] + matrix[h][i])
    g = tuple(map(tuple, g))
    ldl(g)
    even, odd = tuple(range(0, 16, 2)), tuple(range(1, 16, 2))
    block = lambda rows, cols: tuple(tuple(g[i][h] for h in cols) for i in rows)
    a, c, d = block(even, even), block(even, odd), block(odd, odd)
    small = quartic_gram(23, 3)
    expected_a = tuple(tuple(small[i // 2][h // 2] if i % 2 == h % 2 else 0
                             for h in range(8)) for i in range(8))
    assert a == d == expected_a
    assert all(entry for row in c for entry in row)
    inverse_a_c = matmul(inverse_exact(a), c)
    linear = tuple(tuple(-z for z in row) for row in inverse_a_c)
    correction = matmul(transpose(c), inverse_a_c)
    schur = tuple(tuple(d[i][h] - correction[i][h] for h in range(8)) for i in range(8))
    ldl(schur)
    oracle = QuarticSumResponse([(23, 3), (23, 3)],
                               indices=(tuple(range(0, 8, 2)), tuple(range(1, 8, 2))))
    records = []
    boundaries = ((0,) * 8, (1, -2, 3, -1, 2, 0, -3, 1),
                  (10 ** 30 + 1, 0, -10 ** 30, 2, 1, 0, -2, 3))
    for boundary in boundaries:
        target = apply(linear, boundary)
        local = independent_local_values(oracle, target)
        for parent_parity in (0, 1):
            child_parity = (parent_parity - sum(boundary)) % 2
            value, answer = oracle.affine_response(boundary, linear, schur=schur,
                                                   parity=child_parity)
            x = tuple(z for pair in zip(answer.vector, boundary) for z in pair)
            assert sum(x) % 2 == parent_parity
            assert energy(g, x) == value and value.denominator == 1
            expected, count, allocations = exhaustive_parity_allocations(local, child_parity)
            assert value == energy(schur, boundary) + expected
            assert answer.minimizer_count == count
            records.append({"degree": 16, "child_degree": 8, "quartic_child_blocks": 2,
                            "dense_cross_entries": 64, "parent_parity": parent_parity,
                            "boundary_max_bits": max(abs(z).bit_length() for z in boundary),
                            "minimum_conditional_energy": rational_record(value),
                            "minimizer_count": count, "winning_parity_allocations": allocations,
                            "schur_direct_energy_and_independent_allocation_match": True})
    return records


def main():
    start = time.monotonic()
    rng = random.Random(20261201)
    metric_specs = [(Fraction(1), Fraction(0), "identity"),
                    (Fraction(2), Fraction(1), "reduced_boundary"),
                    (Fraction(7, 5), Fraction(-4, 5), "rational_metric")]
    while len(metric_specs) < 15:
        c, a = rng.randint(1, 80), rng.randint(-55, 55)
        if c * c > 2 * a * a:
            metric_specs.append((Fraction(c), Fraction(a), "random"))
    for exponent in (1, 8, 64, 512, 2048):
        for c0, a0 in ((1, 0), (5, 2), (7, -3)):
            c, a = c0, a0
            for _ in range(exponent):
                c, a = 3 * c + 4 * a, 2 * c + 3 * a
            metric_specs.append((Fraction(c), Fraction(a), f"pell_{exponent}"))

    records, queries, ties, leaves = [], 0, 0, 0
    for c, a, label in metric_specs:
        oracle = QuarticResponse(c, a)
        targets = [(Fraction(0),) * 4,
                   (Fraction(1, 2),) * 4,
                   tuple(Fraction(rng.randint(-50, 50), rng.randint(1, 13)) for _ in range(4))]
        # Include targets whose ORIGINAL coordinates are large, yet whose reduced
        # residual has a small denominator. No floating-point approximation.
        large_target = apply(oracle.unit, (Fraction(17, 3), Fraction(-9, 2),
                                          Fraction(41, 7), Fraction(-12, 5)))
        targets.append(large_target)
        local_ties, local_max_leaves = 0, 0
        for target in targets:
            for parity in (None, 0, 1):
                actual = oracle.evaluate(target, parity)
                expected, minima, visited = independent_sphere(oracle, target, parity)
                assert actual.value == expected
                assert actual.minimizer_count == len(minima)
                base, _ = centered_target(apply(oracle.inverse, target))
                offset = tuple(z - x for z, x in zip(actual.reduced_vector, base))
                assert offset in minima
                queries += 1
                leaves += visited
                local_max_leaves = max(local_max_leaves, visited)
                if len(minima) > 1:
                    ties += 1
                    local_ties += 1
        # Exercise the actual Schur-response interface at an affine target.
        b = (Fraction(-7, 3), Fraction(11, 5))
        linear = ((1, 2), (Fraction(1, 7), -3), (2, -1), (0, Fraction(5, 2)))
        offset = (Fraction(1, 3), 0, Fraction(-2, 5), 1)
        schur = ((Fraction(3), Fraction(1, 2)), (Fraction(1, 2), Fraction(2)))
        affine_value, answer = oracle.affine_response(b, linear, offset, schur, parity=1)
        target = tuple(sum(Fraction(v) * x for v, x in zip(row, b)) + t
                       for row, t in zip(linear, offset))
        expected, _, visited = independent_sphere(oracle, target, 1)
        assert affine_value == energy(schur, b) + expected
        assert answer.value == expected
        queries += 1
        leaves += visited
        records.append({"label": label, "input_c_bits": abs(c.numerator).bit_length(),
                        "input_a_bits": abs(a.numerator).bit_length(),
                        "reduced_c": rational_record(oracle.reduced_c),
                        "reduced_a": rational_record(oracle.reduced_a),
                        "unit_max_bits": max(abs(x).bit_length() for row in oracle.unit for x in row),
                        "reduction_steps": oracle.reduction["steps"],
                        "queries": 13, "tie_queries": local_ties,
                        "largest_independent_enumeration_leaf_count": local_max_leaves,
                        "gram_unimodularity_and_parity_verified": True})

    # Explicit tie counts are independent of the metric-reduction code.
    euclidean = QuarticResponse(1, 0)
    for parity, count in ((None, 16), (0, 8), (1, 8)):
        answer = euclidean.evaluate((Fraction(1, 2),) * 4, parity)
        assert answer.value == 1 and answer.minimizer_count == count
    odd_origin = euclidean.evaluate((0, 0, 0, 0), 1)
    assert odd_origin.value == 1 and odd_origin.minimizer_count == 8

    parent_checks = degree_eight_parent_checks()
    sum_checks = quartic_sum_checks(rng)
    degree_sixteen_checks = degree_sixteen_parent_checks()

    output = {"scope": "exact affine CVP response; quartic blocks or supplied orthogonal sums; one optional global parity",
              "candidate_count_per_query": 625,
              "quartic_sum_candidate_count_per_query": "1250 times number of blocks",
              "degree_eight_parent_schur_and_parity_checks": parent_checks,
              "quartic_sum_checks": sum_checks,
              "quartic_sum_query_count": len(sum_checks),
              "degree_sixteen_parent_checks": degree_sixteen_checks,
              "independent_check": "exact rational LDL sphere enumeration",
              "seed": 20261201, "metric_count": len(records), "queries": queries,
              "tie_queries": ties, "independent_leaves": leaves,
              "largest_input_c_bits": max(x["input_c_bits"] for x in records),
              "cases": records, "all_checks_passed": True,
              "growing_degree_orthogonal_quartic_sum_response_implemented": True,
              "general_child_or_global_parent_optimizer_proved": False,
              "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "quartic_reduction_source_sha256": hashlib.sha256(
                  Path(__file__).with_name("arithmetic_descent.py").read_bytes()).hexdigest(),
              "elapsed_seconds": round(time.monotonic() - start, 3)}
    destination = Path(__file__).with_suffix(".json")
    destination.write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps({k: output[k] for k in ("metric_count", "queries", "tie_queries", "quartic_sum_query_count",
                                            "largest_input_c_bits", "all_checks_passed",
                                            "elapsed_seconds")}))


if __name__ == "__main__":
    main()
