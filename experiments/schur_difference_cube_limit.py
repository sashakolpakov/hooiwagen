"""Check the paired Schur lower bound on actual paths of an empty overflow."""

from collections import Counter
from itertools import product

from flint import fmpz
from overflow_difference_jets import ChildMoments
from overflow_regression_cuts import first_overflow, terminal_targets
from overflow_schur_cuts import schur_bound


def nearest_tick(value, prime, scale):
    return (2 * scale * value + prime) // (2 * prime)


def matching_block(weights, prime, scales):
    ticks = [tuple(nearest_tick(x, prime, scale) for x in weights) for scale in scales]
    seen = {}
    for signs in product((-1, 1), repeat=len(weights)):
        key = tuple(
            sum(a * b for a, b in zip(signs, row)) % (2 * scale)
            for row, scale in zip(ticks, scales)
        )
        if key in seen:
            return tuple((a - b) // 2 for a, b in zip(signs, seen[key]))
        seen[key] = signs
    raise AssertionError("the written rounded bins did not collide")


def trace(word, graph, state, start):
    error = 0
    for i, digit in enumerate(word, start):
        state, shift = graph[i][state, digit]
        error += shift
    return state, error


def cube_moments(rows, count, degree):
    moments = [[[0] * count for _ in range(count)] for _ in range(2 * degree + 1)]
    for z, delta in rows:
        for power, matrix in enumerate(moments):
            scale = delta**power
            for i, left in enumerate(z):
                for j, right in enumerate(z):
                    matrix[i][j] += left * right * scale
    return moments


def main():
    n = 32
    prime = 79228162514264337593544297601
    root = 10036722331269305444635444603
    assert fmpz(prime).is_prime() and pow(root, n, prime) == prime - 1
    weights = tuple(
        (pow(root, i, prime) + prime // 2) % prime - prime // 2 for i in range(n)
    )
    layer = n // 2
    starts = (0, 5, 10, 16, 21, 26)
    blocks = [matching_block(weights[i : i + 5], prime, (1, 2)) for i in starts]
    assert all(any(block) for block in blocks)
    grades = [sum(x * x for x in block) for block in blocks]
    left_grade, grade = sum(grades[:3]), sum(grades)
    assert grade ** (n // 2) < prime
    scale, live, edges, generated, width = first_overflow(
        weights, prime, grade, grade + 1
    )
    bridge, terminal = (left_grade, 0), (grade, 0)
    assert scale == 2 and bridge in live[layer]
    assert (terminal, 0) in set(terminal_targets(edges, prime, scale))
    graph = [{(a, d): (b, e) for a, b, d, e in arcs} for arcs in edges]
    raw = []
    for start, block in zip(starts, blocks):
        weights_block = weights[start : start + len(block)]
        d = sum(
            x * (scale * h - prime * nearest_tick(h, prime, scale))
            for x, h in zip(block, weights_block)
        )
        assert d and abs(d) <= 5 * prime // 2
        raw.append(d)
    rows = []
    for signs in product((-1, 1), repeat=len(blocks)):
        word = [0] * n
        for sign, start, block in zip(signs, starts, blocks):
            word[start : start + len(block)] = [sign * x for x in block]
        assert sum(x * x for x in word) == grade
        middle, left_error = trace(word[:layer], graph, (0, 0), 0)
        end, right_error = trace(word[layer:], graph, bridge, layer)
        delta = sum(a * b for a, b in zip(signs, raw))
        assert (
            middle == bridge and end == terminal and delta == left_error + right_error
        )
        assert delta
        rows.append((signs + (1,), delta))
    assert len({delta for _, delta in rows}) == 64

    uppers = []
    for degree in range(5):
        upper = schur_bound(cube_moments(rows, len(blocks) + 1, degree), degree)
        rank = upper.rref()[1]
        assert rank == len(blocks) + 1 - int(degree > 0)
        assert upper[len(blocks), len(blocks)] > 1
        uppers.append(float(upper[len(blocks), len(blocks)]))

    d = 2
    stats = Counter()
    backend = ChildMoments(n + 1, 2 * d)
    left = backend.side(edges, layer, stats)[bridge]
    right = backend.side(edges, layer, stats, terminal)[bridge]
    joint = backend.product(left, right)
    total = joint[0][n][n]
    chart_upper = schur_bound(joint, d)[n, n]
    assert chart_upper > 30 and total >= len(rows)
    print(
        f"n={n}, p={prime}, empty grade {grade}, first overflow {scale}, width {width}, generated {generated}"
    )
    print(
        f"{len(blocks)} independent blocks, {len(rows)} actual distinct paired differences"
    )
    print(f"constant cube Schur at degrees 0–4: {uppers}")
    print(
        f"whole chart: {total} pairs, degree-two constant Schur {float(chart_upper):.9g}"
    )


if __name__ == "__main__":
    main()
