"""Actual empty native charts with many jointly modularly compatible paths."""

from collections import Counter, defaultdict
from itertools import pairwise, product
from math import lcm

from binned_overflow_power_sections import binned_section, binned_side
from congruence_dither_anchors import dot, energy
from flint import fmpq_mat, fmpz
from integral_overflow_sections import (
    chart_module,
    hnf_rows,
    intersect,
    native_affine,
    side_modules,
    sliced_rows,
)
from native_coarse_interval import digit_steps
from overflow_difference_jets import ChildMoments, constant_kernel, explicit_children
from overflow_regression_cuts import first_overflow, terminal_targets


def sign_cloud(weights, prime, scale, moduli):
    scales = [1 << j for j in range(scale.bit_length())]
    rows = [digit_steps(weights, prime, 1, q) for q in scales]
    marks = [[row[2][2] for row in step] for step in rows]
    errors = [row[2][3] for row in rows[-1]]
    modulus = lcm(*moduli)
    groups = defaultdict(list)
    for signs in product((-1, 1), repeat=len(weights)):
        key = tuple(dot(row, signs) % (2 * q) for row, q in zip(marks, scales)) + (
            dot(errors, signs) % (2 * modulus),
        )
        groups[key].append(signs)
    chosen = max(groups.values(), key=len)
    anchor = chosen[0]
    grades = defaultdict(set)
    for signs in chosen[1:]:
        diff = tuple((a - b) // 2 for a, b in zip(signs, anchor))
        grades[energy(diff)].add(diff)
        grades[energy(diff)].add(tuple(-x for x in diff))
    grade, words = max(grades.items(), key=lambda pair: len(pair[1]))
    keys = {word: dot(errors, word) for word in words}
    assert len(set(keys.values())) == len(keys)
    assert all(score % modulus == 0 for score in keys.values())
    assert all(
        dot(row, word) % q == 0 for row, q in zip(marks, scales) for word in keys
    )
    return grade, keys, len(chosen)


def trace(word, start, graph, first):
    state, err = first, 0
    for j, digit in enumerate(word, start):
        state, extra = graph[j][state, digit]
        err += extra
    return state, err


def rank(rows):
    return fmpq_mat(rows).rref()[1] if rows else 0


def separator_control(left, right, degree):
    ordered = sorted([(x, 0) for x in left] + [(y, 1) for y in right])
    alternations = sum(a[1] != b[1] for a, b in pairwise(ordered))
    scalar = [sum(x**k for x, _ in ordered) for k in range(2 * degree + 1)]
    rhs = [sum(x**k for x in right) for k in range(degree + 1)]
    gram = fmpq_mat(
        [[scalar[i + j] for j in range(degree + 1)] for i in range(degree + 1)]
    )
    fitted = gram.solve(fmpq_mat([[y] for y in rhs]))
    loss = len(right) - sum(rhs[i] * fitted[i, 0] for i in range(degree + 1))
    assert 8 * loss >= alternations - degree
    return alternations, float(loss)


def run():
    n, prime, root = 32, 79228162514264337593544297601, 10036722331269305444635444603
    assert fmpz(prime).is_prime() and pow(root, n, prime) == prime - 1
    weights = tuple(
        (pow(root, i, prime) + prime // 2) % prime - prime // 2 for i in range(n)
    )
    layer = n // 2
    moduli = (2, 3, 5, 7)
    proposed_scale = 2
    e_left, left, major_left = sign_cloud(
        weights[: layer - 1], prime, proposed_scale, moduli
    )
    e_right, right, major_right = sign_cloud(
        weights[layer:-1], prime, proposed_scale, moduli
    )
    grade = e_left + e_right
    assert (4 * grade) ** (n // 2) < prime
    cap = grade + 1
    scale, live, edges, generated, width = first_overflow(weights, prime, grade, cap)
    assert scale == proposed_scale
    bridge, terminal = (e_left, 0), (grade, 0)
    assert bridge in live[layer] and (terminal, 0) in set(
        terminal_targets(edges, prime, scale)
    )
    graph = [
        {(source, digit): (dest, err) for source, dest, digit, err in row}
        for row in edges
    ]
    for word, value in left.items():
        assert trace(word + (0,), 0, graph, (0, 0)) == (bridge, value)
    for word, value in right.items():
        assert trace(word + (0,), layer, graph, bridge) == (terminal, value)
    bad_left, bad_right = set(left.values()), {-s for s in right.values()}
    assert not bad_left & bad_right
    foreign_differences = {a - b for a in bad_left for b in bad_right}
    assert len(foreign_differences) == len(left) * len(right)
    assert all(z % lcm(*moduli) == 0 for z in foreign_differences)

    degree = 2
    stats = Counter()
    left_powers = side_modules(edges, degree, layer, stats)[bridge]
    right_powers = side_modules(edges, degree, layer, stats, terminal)[bridge]
    power_section = chart_module(left_powers, right_powers, 0, n)
    merged = power_section
    for modulus in moduli:
        left_binned = binned_side(edges, degree, modulus, layer, stats)[bridge]
        right_binned = binned_side(edges, degree, modulus, layer, stats, terminal)[
            bridge
        ]
        merged = intersect(
            merged, binned_section(left_binned, right_binned, 0, modulus, n), n + 1
        )
    # This is a rational anchor/rank lower bound from explicitly written subclouds.
    lp = hnf_rows(
        [
            list(x) + [0] * (layer + 1) + [s**j for j in range(degree + 1)]
            for x, s in left.items()
        ]
    )
    rp = hnf_rows(
        [
            [0] * layer + list(y) + [0] + [(-s) ** j for j in range(degree + 1)]
            for y, s in right.items()
        ]
    )
    specific = chart_module(lp, rp, 0, n)
    assert intersect(merged, specific, n + 1) == specific
    physical_rank = rank([list(word) + [1] for word in left]) - 1
    physical_rank += rank([list(word) + [1] for word in right]) - 1
    assert len(specific) - 1 >= physical_rank - degree
    affine = native_affine(merged, weights, prime)
    height, _ = sliced_rows(merged)
    index = None
    if affine is not None and affine[1].nrows() == n:
        determinant = abs(affine[1].det())
        assert determinant.q == 1 and int(determinant) % prime == 0
        index = int(determinant) // prime
        origin, directions = affine
        assert index == 4
        assert sum(origin[:layer]) % 2 == e_left % 2
        assert sum(origin[layer:]) % 2 == e_right % 2
        assert all(
            int(sum(v[:layer])) % 2 == int(sum(v[layer:])) % 2 == 0
            for v in directions.tolist()
        )
    print(
        "Native",
        n,
        prime,
        "empty grade",
        grade,
        "cap",
        cap,
        "overflow",
        scale,
        width,
        "generated",
        generated,
        "side grades",
        e_left,
        e_right,
    )
    print(
        "Anchor classes",
        major_left,
        major_right,
        "physical side populations",
        len(left),
        len(right),
        "distinct violating differences",
        len(foreign_differences),
        "cloud product dimension",
        physical_rank,
        "cloud power dimension",
        len(specific) - 1,
    )
    print(
        "Whole chart",
        "height",
        height,
        "power rank",
        len(power_section),
        "binned power rank",
        len(merged),
        "native affine dimension",
        None if affine is None else affine[1].nrows(),
        dict(stats),
        flush=True,
    )
    print("Native section index over P", index)
    print("Quadratic separation", separator_control(bad_left, bad_right, 2), flush=True)
    detector = ChildMoments(n + 1, 2 * degree)
    jet_left = explicit_children(
        [(x + (0,) * (layer + 1) + (1,), s) for x, s in left.items()], 2 * degree
    )
    jet_right = explicit_children(
        [((0,) * layer + y + (0, 0), -s) for y, s in right.items()], 2 * degree
    )
    equations = constant_kernel(detector.product(jet_left, jet_right), degree)
    only_constant = any(not any(row[:-1]) and row[-1] for row in equations)
    print(
        "Degree-two difference-jet on the explicit subcloud:",
        "empty" if only_constant else n - len(equations),
        flush=True,
    )


if __name__ == "__main__":
    run()
