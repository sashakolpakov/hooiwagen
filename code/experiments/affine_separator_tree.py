"""Balanced binary factor counts with a cached top-down physical witness.

A leaf is a nonnegative integer-valued function specified by a signed sum of
integer-weighted affine flats on binary linear readings. The rank cap limits
exact quotient expansion. A positive error cap enables an exactly verified sparse
or periodic-plus-point representation. Cap failure is distinct from emptiness.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass
from random import Random

from affine_separator_compression import (
    Priced,
    canonical,
    compress,
    orthogonal,
    parity,
    span,
)
from quadratic_carry_readout import affine_space, lift


class RankCap(Exception):
    pass


def coordinates(v, basis):
    out = 0
    for i, w in enumerate(basis):
        if v & (1 << (w.bit_length() - 1)):
            v ^= w
            out |= 1 << i
    if v:
        raise ValueError("Reading lies outside the stated span")
    return out


def intersection(a, b):
    # Kernel of A -> ambient/B; carry each actual A-combination through elimination.
    pivots = {}
    same = []
    for original in a:
        rest = orig = original
        for row in b:
            if rest & (1 << (row.bit_length() - 1)):
                rest ^= row
        while rest:
            lead = rest.bit_length() - 1
            if lead not in pivots:
                pivots[lead] = rest, orig
                break
            rem, preimage = pivots[lead]
            rest ^= rem
            orig ^= preimage
        if not rest:
            same.append(orig)
    return span(same)


def restriction_masks(bigger, smaller):
    return [coordinates(v, bigger) for v in smaller]


def evaluate_rows(masks, x):
    return sum(parity(m & x) << i for i, m in enumerate(masks))


def flat_description(d, point, directions):
    return tuple((u, parity(u & point)) for u in orthogonal(d, directions))


def image(d, flat, readings):
    point, dirs = affine_space(d, flat)
    out0 = evaluate_rows(readings, point)
    move = span(evaluate_rows(readings, v) for v in dirs)
    return flat_description(len(readings), out0, move), 1 << (len(dirs) - len(move))


def terms_of(code):
    if code.table is None:
        raise RankCap("An attained quotient exceeded the requested rank")
    out = []
    for key, w in enumerate(code.table):
        if not w:
            continue
        if w < 0 or int(w) != w:
            raise ValueError("Physical counts must be nonnegative integers")
        pins = [(u, (key >> i) & 1) for i, u in enumerate(code.frequencies)]
        point, dirs = affine_space(len(code.directions), pins)
        origin = lift(code.base, code.directions, point)
        moves = [lift(0, code.directions, v) for v in dirs]
        out.append((int(w), flat_description(code.ambient, origin, moves)))
    return out


def pullback(flat, rows):
    return tuple((lift(0, rows, a), b) for a, b in flat)


def slice_mass(d, terms, pins):
    total = 0
    for w, flat in terms:
        hit = canonical(flat + tuple(pins))
        if hit is not None:
            total += w * (1 << (d - len(hit)))
    if total < 0:
        raise ValueError("Negative conditional physical mass")
    return total


@dataclass
class Factor:
    # Auxiliary readings can be declared even when an input formula cancels
    # them; all support restrictions and unused original coordinates are charged.
    readings: tuple
    terms: list

    def value(self, x):
        return sum(w for w, flat in self.terms if all(parity(u & x) == b for u, b in flat))


class Node:
    def __init__(self, indices, factors):
        self.indices = indices
        self.left = self.right = self.factor = None
        if len(indices) == 1:
            self.factor = factors[indices[0]]
            self.space = span(
                [*self.factor.readings, *(a for _, flat in self.factor.terms for a, _ in flat)]
            )
        else:
            cut = len(indices) // 2
            self.left = Node(indices[:cut], factors)
            self.right = Node(indices[cut:], factors)
            self.space = span(self.left.space + self.right.space)


class Solver:
    def __init__(self, dimension, factors, cap, error_cap=0):
        if min(dimension, cap, error_cap) < 0:
            raise ValueError("Negative dimension or representation budget")
        if not factors:
            raise ValueError("Supply at least one leaf")
        self.dimension = dimension
        self.factors = factors
        self.cap = cap
        self.error_cap = error_cap
        if any(v < 0 or v >> dimension for f in factors for v in f.readings):
            raise ValueError("Invalid physical reading")
        self.root = Node(tuple(range(len(factors))), factors)
        if any(v >> dimension for v in self.root.space):
            raise ValueError("Invalid physical leaf equation")
        self.work = Counter()
        self.compile(self.root, [])
        self.count = self.root.code.value(0) * (1 << (dimension - len(self.root.space)))

    def compile(self, node, external):
        node.edge = intersection(node.space, external)
        self.work["compiled nodes"] += 1
        self.work["largest boundary"] = max(self.work["largest boundary"], len(node.edge))
        terms = defaultdict(int)
        if node.factor is not None:
            node.joint_space = node.space
            for weight, flat in node.factor.terms:
                term = canonical((coordinates(a, node.space), b) for a, b in flat)
                if term is not None:
                    terms[term] += weight
        else:
            left, right = node.left, node.right
            self.compile(left, span(external + right.space))
            self.compile(right, span(external + left.space))
            node.joint_space = span(left.edge + right.edge)
            node.left_read = restriction_masks(node.joint_space, left.edge)
            node.right_read = restriction_masks(node.joint_space, right.edge)
            for w, a in left.terms:
                for v, b in right.terms:
                    self.work["child term pairs"] += 1
                    hit = canonical(pullback(a, node.left_read) + pullback(b, node.right_read))
                    if hit is not None:
                        terms[hit] += w * v
        node.joint = [(w, a) for a, w in terms.items() if w]
        node.parent_read = restriction_masks(node.joint_space, node.edge)
        d = len(node.joint_space)
        projected = []
        for w, a in node.joint:
            flat, ways = image(d, a, node.parent_read)
            projected.append((w * ways, flat, 0))
        priced = Priced(len(node.edge), projected)
        if self.error_cap:
            node.terms = self.robust_terms(priced)
            node.code = Factor((), node.terms)
        else:
            node.code, _ = compress(priced, self.cap)
            node.terms = terms_of(node.code)
            self.work["largest quotient"] = max(
                self.work["largest quotient"], len(node.code.frequencies)
            )
        self.work["retained terms"] += len(node.terms)

    def robust_terms(self, priced):
        from robust_affine_separator import solve

        answer, stats = solve(priced, self.error_cap, self.cap)
        if answer is None:
            raise RankCap("No representation verified within the period and exception budgets")
        parts = []
        if answer[0] == "sparse":
            points = answer[1]
            self.work["sparse nodes"] += 1
        else:
            _, background, points = answer
            self.work["periodic nodes"] += 1
            self.work["largest quotient"] = max(
                self.work["largest quotient"], stats["cosets"].bit_length() - 1
            )
            self.work["period tests"] += stats["period_tests"]
            self.work["point corrections"] += len(points)
            for (flat, char), weight in background.terms.items():
                assert char == 0 and weight >= 0 and int(weight) == weight
                parts.append((int(weight), flat))
        for x, w in points.items():
            assert int(w) == w
            if answer[0] == "sparse":
                assert w >= 0
            self.work["negative point terms"] += int(w < 0)
            flat = tuple((1 << j, (x >> j) & 1) for j in range(priced.d))
            parts.append((int(w), flat))
        return parts

    def witness(self):
        if not self.count:
            return None
        equations = []

        def descend(node, label):
            self.work["witness nodes"] += 1
            d = len(node.joint_space)
            pins = [(v, (label >> i) & 1) for i, v in enumerate(node.parent_read)]
            total = slice_mass(d, node.joint, pins)
            self.work["cached slice queries"] += 1
            assert total == node.code.value(label) and total > 0
            z = 0
            for i in range(d):
                zero = slice_mass(d, node.joint, pins + [(1 << i, 0)])
                self.work["cached slice queries"] += 1
                assert 0 <= zero <= total
                bit = int(zero == 0)
                total = total - zero if bit else zero
                z |= bit << i
                pins.append((1 << i, bit))
            if node.factor is not None:
                equations.extend((u, (z >> i) & 1) for i, u in enumerate(node.space))
            else:
                descend(node.left, evaluate_rows(node.left_read, z))
                descend(node.right, evaluate_rows(node.right_read, z))

        descend(self.root, 0)
        solution = affine_space(self.dimension, equations)
        assert solution is not None
        x, _ = solution
        assert all(f.value(x) > 0 for f in self.factors)
        return x


def circuit_leaves(program):
    leaves = []
    for L, M, E in program.gates:
        pieces = []
        for bit in (0, 1):
            eqs = (L ^ bit, E ^ (M if bit else 0))
            pieces.append((1, tuple((f >> 1, f & 1) for f in eqs)))
        leaves.append(Factor((), pieces))
    leaves.append(Factor((), [(1, tuple((f >> 1, f & 1) for f in program.equations))]))
    return leaves


def native_replay():
    from gate_parity_readout import BinarySums

    n, p, omega, target, anchor = 8, 17, 6, 17, 2
    weights = [(pow(omega, i, p) + p // 2) % p - p // 2 for i in range(n)]
    program = BinarySums(n)
    program.add(weights, target)
    program.pin(anchor, 1)
    program.add([1] * n, 3)
    leaves = circuit_leaves(program)
    solver = Solver(program.variables, leaves, cap=9)
    compiled = solver.work["compiled nodes"]
    lifted = solver.witness()
    assert lifted is not None and compiled == solver.work["compiled nodes"]
    x = lifted & ((1 << n) - 1)
    direct = {
        v
        for v in range(1 << n)
        if v.bit_count() == 3
        and (v >> anchor) & 1
        and sum(h for i, h in enumerate(weights) if (v >> i) & 1) == target
    }
    assert direct == {x} and solver.count == 1
    assert len({s * pow(omega, i, p) % p for i in range(n) for s in (-1, 1)}) == 2 * n
    print(
        "Native exact score and grade, count, word and work",
        target,
        3,
        int(solver.count),
        tuple(i for i in range(n) if x & (1 << i)),
        dict(solver.work),
    )


def wide_replay():
    # The common core obeys 32 actual affine equations. Each side has one
    # genuine AND graph y=x_i*z per core bit with its own private z and y.
    # Every one of the 320 original bits occurs in an original constraint.
    d = 64
    equations = tuple(((1 << i) | (1 << (i + 32)), i % 2) for i in range(32))
    plane = Factor((), [(1, equations)])

    def side(which):
        result = [plane]
        for i in range(d):
            x = 1 << i
            z = 1 << (d + 2 * (d * which + i))
            y = z << 1
            result.append(Factor((), [(1, ((x, 0), (y, 0))), (1, ((x, 1), (z ^ y, 0)))]))
        return result

    solver = Solver(5 * d, side(0) + side(1), cap=0)
    assert solver.count == 1 << (32 + 2 * d)
    word = solver.witness()
    assert all(f.value(word) == 1 for f in solver.factors)
    assert solver.work["largest boundary"] == 64 and solver.work["largest quotient"] == 0
    print("Wide seam, global count and work", int(solver.count), dict(solver.work))


def robust_replay():
    d = 24
    top = 1 << (d - 1)
    inside = top | 1
    outside = 0

    def singleton(x):
        return tuple((1 << i, (x >> i) & 1) for i in range(d))

    # The two identical integer-weighted factors are zero below the top
    # hyperplane except at 0. Inside the hyperplane their background is
    # 1+x_0, but one value 2 is missing. This increment is a negative term.
    terms = [
        (1, ((top, 1),)),
        (1, ((top, 1), (1, 1))),
        (-2, singleton(inside)),
        (1, singleton(outside)),
    ]
    factor = Factor((), terms)
    solver = Solver(d, [factor, factor], cap=1, error_cap=2)
    assert solver.count == 5 * (1 << (d - 2)) - 3
    assert solver.work["periodic nodes"] == 2 and solver.work["point corrections"] == 4
    assert solver.work["negative point terms"] == 2 and solver.work["largest quotient"] == 1
    assert any(w < 0 for w, _ in solver.root.joint)
    compiled = solver.work["compiled nodes"]
    assert solver.witness() == outside and solver.work["compiled nodes"] == compiled
    print("Robust seam, count, outside word and work", solver.count, outside, dict(solver.work))


def small_comparisons():
    rng = Random(82)
    for d in range(1, 7):
        for _ in range(4):
            factors = []
            for j in range(rng.randrange(1, 9)):
                a, b = rng.randrange(1 << d), rng.randrange(2)
                # Include positive multiplicity, unused directions, and a signed
                # expression whose realized values are nonnegative.
                coeff = rng.choice([1, 2, -1])
                factors.append(Factor((), [(1, ()), (coeff, ((a, b),))]))
            solver = Solver(d, factors, cap=d)
            direct = 0
            for x in range(1 << d):
                weight = 1
                for f in factors:
                    weight *= f.value(x)
                direct += weight
            assert solver.count == direct and (solver.witness() is None) == (direct == 0)
    empty = Solver(2, [Factor((), [(1, ((1, 0),))]), Factor((), [(1, ((1, 1),))])], 2)
    assert not empty.count and empty.witness() is None
    weighted = Factor((), [(1, ()), (1, ((1, 0),))])
    try:
        Solver(2, [weighted, weighted], 0)
    except RankCap:
        pass
    else:
        raise AssertionError("A weighted nonconstant boundary exceeded the zero-rank cap")


if __name__ == "__main__":
    small_comparisons()
    native_replay()
    wide_replay()
    robust_replay()
