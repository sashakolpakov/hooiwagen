"""Price an input-generated flag one projected Babai center and signed row at a time.

The same native LLL seed defines every level of one full conductor flag.
The edit budget counts signed quotient-row deviations across all its levels.
The scalar leaf uses ordinary exact nearest-integer search, excluding zero.
No subcall uses a CVP/SVP oracle. --first-edge-only permits edits only at the
first split. The default has one edit anywhere and the native LLL incumbent.
"""
import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
import json
from math import lcm

from flint import fmpz, fmpz_mat
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from multiplicative_gaussian_replay import rotate
from native_support_sphere import sphere

DEFAULT_P = 79228162514264337593544297601
DEFAULT_OMEGA = 10036722331269305444635444603


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def plus(x, y, scale=1):
    return tuple(a + scale * b for a, b in zip(x, y))


def combination(c, rows):
    return tuple(dot(c, column) for column in zip(*rows))


def matrix_rows(matrix):
    return tuple(tuple(map(int, row)) for row in matrix.tolist())


def nearest(z):
    # An exact tie is rounded towards positive infinity.
    return (2 * z.numerator + z.denominator) // (2 * z.denominator)


@dataclass
class Edge:
    dimension: int
    direction: tuple
    inverse_numerator: tuple
    denominator: int
    kernel: tuple
    lifts: tuple
    babai_rows: tuple
    gram_schmidt: tuple


def build_edge(rows, anchor):
    n = len(anchor)
    d = len(rows) // 2
    # Rows are in original physical coordinates, including at an affine node.
    basis = fmpz_mat(rows)
    direction = fmpz_mat([rotate(anchor, j * (n // d)) for j in range(d)])
    inverse = (direction * direction.transpose()).inv()
    denominator = lcm(*(int(v.denominator) for v in inverse.entries()))
    adj = fmpz_mat([[int(v * denominator) for v in row] for row in inverse.tolist()])
    projected = basis * denominator - basis * direction.transpose() * adj * direction
    reduced, transform = projected.lll(transform=True)
    assert transform * projected == reduced and abs(transform.det()) == 1

    fiber, image, lifts = [], [], []
    for u, x in zip(matrix_rows(reduced), matrix_rows(transform * basis)):
        if any(u):
            image.append(u)
            lifts.append(x)
        else:
            fiber.append(x)
    assert len(image) == len(fiber) == d
    kernel, change = fmpz_mat(fiber).lll(transform=True)
    assert change * fmpz_mat(fiber) == kernel and abs(change.det()) == 1

    orthogonal, babai, mu = [], [], []
    for u in image:
        vec = list(map(Fraction, u))
        coeffs = []
        for v in orthogonal:
            c = dot(u, v) / dot(v, v)
            coeffs.append(c)
            vec = [x - c * y for x, y in zip(vec, v)]
        length = dot(vec, vec)
        assert length > 0
        orthogonal.append(vec)
        babai.append(tuple(-denominator * x / length for x in vec))
        mu.append(tuple(coeffs))
    return Edge(2 * d, matrix_rows(direction), matrix_rows(adj), denominator,
                matrix_rows(kernel), tuple(lifts), tuple(babai), tuple(mu))


def center(edge, origin):
    # The scaled GS axes annihilate the direction, so dot directly with origin.
    base = [dot(origin, row) for row in edge.babai_rows]
    coeffs = [0] * len(base)
    for j in reversed(range(len(coeffs))):
        correction = sum(coeffs[l] * edge.gram_schmidt[l][j]
                         for l in range(j + 1, len(coeffs)))
        coeffs[j] = nearest(base[j] - correction)
    return plus(origin, combination(coeffs, edge.lifts))


def through_cap(edge, y, ceiling):
    inner = tuple(dot(y, v) for v in edge.direction)
    projection = energy(y) * edge.denominator - dot(inner, combination(inner, edge.inverse_numerator))
    assert projection >= 0
    return projection <= ceiling * edge.denominator


def signed_edits(width, budget, start=0):
    """All sparse integer offsets through the total absolute coefficient budget."""
    yield (), 0
    for index in range(start, width):
        for magnitude in range(1, budget + 1):
            for tail, tail_cost in signed_edits(width, budget - magnitude, index + 1):
                for value in (-magnitude, magnitude):
                    yield ((index, value),) + tail, magnitude + tail_cost


def run(n, p, omega, edits=1, first_edge_only=False, audit=False):
    if n < 2 or n & (n - 1) or p == 2 or not fmpz(p).is_prime() or pow(omega, n, p) != p - 1:
        raise ValueError("Require a dyadic degree and an odd split prime with primitive root.")
    if edits < 0:
        raise ValueError("The edit budget must be nonnegative.")
    original = tuple(map(tuple, reduce_rows(native_basis(n, p, omega), .99)))
    cap = min(map(energy, original))
    tested, passed, flags, leaves = Counter(), Counter(), Counter(), 0
    hits = {}

    def visit(flag, seed_index, j, origin, budget, path):
        nonlocal leaves
        if j == len(flag):
            leaves += 1
            a = flag[-1].kernel[0]
            c = nearest(Fraction(-dot(origin, a), energy(a)))
            for v in (c, c - 1, c + 1):
                x = plus(origin, a, v)
                h = energy(x)
                if 0 < h <= cap and h not in hits:
                    assert evaluate(x, omega, p) == 0
                    hits[h] = {"seed": seed_index, "path": path, "scalar": v, "word": x}
            return
        edge = flag[j]
        y0 = center(edge, origin)
        local_budget = budget if j == 0 or not first_edge_only else 0
        for offset, cost in signed_edits(len(edge.lifts), local_budget):
            y = y0
            for index, value in offset:
                y = plus(y, edge.lifts[index], value)
            tested[edge.dimension] += 1
            if through_cap(edge, y, cap):
                passed[edge.dimension] += 1
                visit(flag, seed_index, j + 1, y, budget - cost,
                      path + [{"dimension": edge.dimension, "edits": offset}])

    for i, anchor in enumerate(original):
        rows, flag = original, []
        while len(rows) > 1:
            edge = build_edge(rows, anchor)
            flags[edge.dimension] += 1
            rows = edge.kernel
            flag.append(edge)
        visit(flag, i, 0, (0,) * n, edits, [])

    best = min([cap] + list(hits))
    result = {"input": [n, p, omega], "lll_incumbent": cap, "edits": edits,
              "first_edge_only": first_edge_only, "flags_at_node_dimension": dict(sorted(flags.items())),
              "proposals": dict(sorted(tested.items())), "retained": dict(sorted(passed.items())),
              "scalar_leaf_calls": leaves, "best_including_input": best,
              "attained_energies": sorted(hits), "winning_path": hits.get(best)}
    if audit:
        word, nodes, aborted = sphere(original, best - 1, None)
        result["independent_global_audit"] = {"through": best - 1, "shorter_word": word,
                                              "nodes": nodes, "aborted": aborted,
                                              "certified": word is None and not aborted}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=32)
    parser.add_argument("--p", type=int, default=DEFAULT_P)
    parser.add_argument("--omega", type=int, default=DEFAULT_OMEGA)
    parser.add_argument("--edits", type=int, default=1)
    parser.add_argument("--first-edge-only", action="store_true")
    parser.add_argument("--audit-global", action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(args.n, args.p, args.omega, args.edits, args.first_edge_only, args.audit_global),
                     indent=2))
