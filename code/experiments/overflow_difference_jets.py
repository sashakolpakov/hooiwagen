"""Learn sparse-violation affine rows without enumerating joined key values."""

import argparse
from collections import Counter
from math import comb

from affine_residual_carry_search import affine_walk, compile_flag
from congruence_dither_anchors import SplitBall, energy
from flint import fmpq, fmpq_mat
from overflow_regression_cuts import (
    affine_native_chart,
    chart_path,
    first_overflow,
    side_records,
    terminal_targets,
)


class ChildMoments:
    def __init__(self, size, max_degree):
        self.size, self.degree = size, max_degree
        self.width = 1 + size + size * size
        self.binomial = [
            [comb(i, j) for j in range(i + 1)] for i in range(max_degree + 1)
        ]

    def origin(self, ones):
        mark = [0] * self.size
        mark[-1] = ones
        return [[1] + mark + [x * y for x in mark for y in mark]] + [
            [0] * self.width for _ in range(self.degree)
        ]

    def shift(self, moments, addend):
        if not addend:
            return [r.copy() for r in moments]
        powers = [addend**i for i in range(self.degree + 1)]
        rows = []
        for k in range(self.degree + 1):
            moved = [0] * self.width
            for j in range(k + 1):
                coeff = powers[k - j] * self.binomial[k][j]
                for i, old in enumerate(moments[j]):
                    moved[i] += coeff * old
            rows.append(moved)
        return rows

    def move(self, moments, site, digit, delta):
        moved = self.shift(moments, delta)
        if digit:
            for row in moved:
                for j in range(self.size):
                    cross = digit * row[1 + j]
                    row[1 + self.size + site * self.size + j] = cross
                    row[1 + self.size + j * self.size + site] = cross
                row[1 + site] = digit * row[0]
                row[1 + self.size + site * self.size + site] = digit * digit * row[0]
        return moved

    def side(self, edges, layer, stats, terminal=None):
        n = len(edges)
        states = {
            (0, 0) if terminal is None else terminal: self.origin(int(terminal is None))
        }
        sites = range(layer) if terminal is None else range(n - 1, layer - 1, -1)
        for site in sites:
            nxt = {}
            for source, dest, digit, error in edges[site]:
                start, end, delta = (
                    (source, dest, error)
                    if terminal is None
                    else (dest, source, -error)
                )
                if start not in states:
                    continue
                stats["child_moment_updates"] += 1
                moved = self.move(states[start], site, digit, delta)
                if end not in nxt:
                    nxt[end] = moved
                else:
                    for into, part in zip(nxt[end], moved):
                        for j, value in enumerate(part):
                            into[j] += value
            states = nxt
        return states

    def product(self, left, right):
        size = self.size
        joint = []
        for k in range(self.degree + 1):
            covariance = [[0] * size for _ in range(size)]
            for a in range(k + 1):
                b = k - a
                coeff = self.binomial[k][a] * (-1 if b % 2 else 1)
                l, r = left[a], right[b]
                for i in range(size):
                    for j in range(size):
                        ij = 1 + size + i * size + j
                        covariance[i][j] += coeff * (
                            l[ij] * r[0]
                            + l[0] * r[ij]
                            + l[1 + i] * r[1 + j]
                            + r[1 + i] * l[1 + j]
                        )
            joint.append(covariance)
        return joint


def explicit_children(records, degree):
    size = len(records[0][0])
    rows = []
    for power in range(degree + 1):
        row = [0] * (1 + size + size * size)
        for word, score in records:
            feature = [1] + list(word) + [x * y for x in word for y in word]
            for j, value in enumerate(feature):
                row[j] += score**power * value
        rows.append(row)
    return rows


def reduce_equations(rows):
    if not rows:
        return []
    reduced, rank = fmpq_mat(rows).rref()
    return reduced.tolist()[:rank]


def block_gram(joint, degree):
    """Unnormalized exact Hankel Gram of the full paired physical jet."""
    size = len(joint[0])
    if len(joint) <= 2 * degree:
        raise ValueError("Insufficient mixed moments for the requested jet")
    return fmpq_mat(
        [
            [x for j in range(degree + 1) for x in joint[i + j][row]]
            for i in range(degree + 1)
            for row in range(size)
        ]
    )


def constant_kernel(joint, degree):
    size = len(joint[0])
    reduced, rank = block_gram(joint, degree).rref()
    columns = (degree + 1) * size
    pivots = [next(j for j in range(columns) if reduced[i, j]) for i in range(rank)]
    projection = []
    for free in sorted(set(range(columns)) - set(pivots)):
        vector = [fmpq(int(i == free)) for i in range(size)]
        for i, col in enumerate(pivots):
            if col >= size:
                break
            vector[col] = -reduced[i, free]
        if any(vector):
            projection.append(vector)
    return reduce_equations(projection)


def audit_pair_moments(joint, edges, layer, bridge, terminal, target):
    left, _ = side_records(edges, layer, bridge)
    right, _ = side_records(edges, layer, bridge, terminal)
    size = len(joint[0])
    direct = [[[0] * size for _ in range(size)] for _ in joint]
    for x, u in left:
        for y, error in right:
            mark = x + y + (1,)
            diff = u + error - target
            power = 1
            for matrix in direct:
                for i, a in enumerate(mark):
                    for j, b in enumerate(mark):
                        matrix[i][j] += power * a * b
                power *= diff
    assert direct == joint


def vector_control():
    # The square reading violates the cut for 38 distinct differences.
    # One vector-linear polynomial still encodes the cut exactly.
    scores = range(-10, 11)
    left = [((s, s * s, 0, 0, 1), s) for s in scores]
    right = [((0, 0, s, s * s, 0), s) for s in scores]
    backend = ChildMoments(5, 2)
    moments = backend.product(explicit_children(left, 2), explicit_children(right, 2))
    kernel = constant_kernel(moments, 1)
    assert len(kernel) == 2
    assert reduce_equations(kernel + [[0, 1, 0, -1, 0]]) == kernel


def replay(n, prime, root, grade, cap, degree):
    weights = tuple(
        (pow(root, i, prime) + prime // 2) % prime - prime // 2 for i in range(n)
    )
    scale, live, edges, _, width = first_overflow(weights, prime, grade, cap)
    layer = max(range(1, n), key=lambda i: len(live[i]))
    graph = [
        {(source, digit): (dest, error) for source, dest, digit, error in row}
        for row in edges
    ]
    stats = Counter()
    ranges = Counter()
    ranks = Counter()
    outputs = set()
    backend = ChildMoments(n + 1, 2 * degree)
    prefix = backend.side(edges, layer, stats)
    done_audit = False
    for terminal, target in terminal_targets(edges, prime, scale):
        suffix = backend.side(edges, layer, stats, terminal)
        for bridge in sorted(prefix.keys() & suffix.keys()):
            joint = backend.product(
                prefix[bridge], backend.shift(suffix[bridge], target)
            )
            if not done_audit:
                audit_pair_moments(joint, edges, layer, bridge, terminal, target)
                done_audit = True
            stats["charts"] += 1
            previous = constant_kernel(joint, 0)
            learned = constant_kernel(joint, degree)
            ranks[len(learned) - len(previous)] += 1
            affine = affine_native_chart(learned, weights, prime)
            if affine is None:
                stats["affine_empty"] += 1
                continue
            origin, lattice = affine
            ranges[lattice.nrows()] += 1
            metrics = [fmpq(1)] * n
            flag = compile_flag(lattice, metrics)
            for word, _ in affine_walk(flag, origin, metrics, grade, stats):
                stats["enumerated"] += 1
                if energy(word) == grade and chart_path(
                    word, layer, bridge, terminal, target, graph
                ):
                    outputs.add(word)
    truth = {
        word for word in SplitBall(prime, weights, grade).fiber(0, grade) if any(word)
    }
    assert outputs == truth
    print(
        prime,
        "overflow",
        scale,
        width,
        "degree",
        degree,
        "words",
        len(outputs),
        "rank gains",
        dict(sorted(ranks.items())),
        "native dimensions",
        dict(sorted(ranges.items())),
        "work",
        dict(stats),
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree", type=int, default=2)
    args = parser.parse_args()
    vector_control()
    for fixture in ((8, 337, 191, 6, 45), (16, 641, 160, 4, 100)):
        replay(*fixture, args.degree)
