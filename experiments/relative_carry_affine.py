"""Price two source-selected affine conductor cuts in the native n=8 example."""

from fractions import Fraction
from itertools import combinations, product
from math import isqrt, prod

from flint import fmpq_mat, fmpz_mat
from folded_anchor_windows import (
    energy,
    evaluate,
    first_in_ball,
    gram_schmidt,
    integer_rows,
    reduce_rows,
)
from relative_carry_collisions import (
    physical_shell,
    positive_definite,
    relative_rows,
    variance_bound,
)


def select_pair(n, d, p, omega, cap):
    rotations = [pow(omega, j * (n // d), p) for j in range(2 * d)]
    representatives = sorted(
        {min(s * r % p for r in rotations) for s in range(1, 4 * n + 1)}
    )
    grams = {}
    for s in representatives:
        rows = fmpz_mat(relative_rows(s, n, d, p, omega))
        grams[s] = rows.transpose() * rows
    identity = fmpz_mat([[int(i == j) for i in range(n)] for j in range(n)])
    for probes, (s, t) in enumerate(combinations(representatives, 2), 1):
        total = grams[s] + grams[t]
        if positive_definite(4 * p * p * identity - cap * total):
            v = variance_bound(total, 2 * p * p, cap)
            print(
                "representatives, candidate pairs checked, selected pair, mean-square bound",
                len(representatives),
                probes,
                (s, t),
                v,
            )
            return s, t
    raise AssertionError("no four-fiber certificate")


def solve_fiber(rows, target, prime):
    matrix = fmpz_mat(rows).transpose()
    n, d = matrix.nrows(), matrix.ncols()
    hnf, transform = matrix.hnf(transform=True)
    assert hnf == transform * matrix and abs(transform.det()) == 1 and hnf.rank() == d
    top = fmpz_mat(integer_rows(hnf)[:d])
    coordinates = fmpz_mat([[prime * x for x in target]]) * top.inv()
    if any(t.denominator != 1 for t in coordinates.entries()):
        return None
    extended = [int(t) for t in coordinates.entries()] + [0] * (n - d)
    offset = integer_rows(fmpz_mat([extended]) * transform)[0]
    kernel = reduce_rows(integer_rows(transform)[d:], 0.99)
    assert fmpz_mat(kernel) * matrix == fmpz_mat(n - d, d)
    assert fmpz_mat([offset]) * matrix == fmpz_mat([[prime * x for x in target]])
    return offset, kernel


def affine_minimum(offset, basis):
    if not any(offset):
        best = min(basis, key=energy)
        total = 0
        while True:
            result, nodes = first_in_ball(basis, energy(best) - 1)
            total += nodes
            if result is None:
                return best, total
            best = result

    rows = [*basis, offset]
    lengths, projections = gram_schmidt(rows)
    rank = len(basis)
    coefficients = [0] * rank + [1]

    def shift(j):
        return sum(
            (coefficients[i] * projections[i][j] for i in range(j + 1, rank + 1)),
            Fraction(0),
        )

    def point():
        return [sum(a * x for a, x in zip(coefficients, col)) for col in zip(*rows)]

    for j in reversed(range(rank)):
        coefficients[j] = round(-shift(j))
    best = point()
    nodes = 0

    def visit(j, fixed_cost):
        nonlocal nodes, best
        nodes += 1
        remaining = energy(best) - 1 - fixed_cost
        if remaining < 0:
            return
        if j < 0:
            best = point()
            return
        center = shift(j)
        scale = center.denominator
        rad2 = remaining * scale**2 / lengths[j]
        radius = isqrt(rad2.numerator // rad2.denominator)
        lo = -((radius + center.numerator) // scale)
        hi = (radius - center.numerator) // scale
        for v in sorted(
            range(lo, hi + 1), key=lambda x: (abs(x * scale + center.numerator), x)
        ):
            coefficients[j] = v
            visit(j - 1, fixed_cost + lengths[j] * (v + center) ** 2)

    visit(rank - 1, lengths[-1])
    return best, nodes


def integer_interval(center, radius_squared):
    denominator = center.denominator
    radius = radius_squared * denominator**2
    width = isqrt(radius.numerator // radius.denominator)
    lo = -((width - center.numerator) // denominator)
    hi = (center.numerator + width) // denominator
    return range(lo, hi + 1)


def rational(value):
    return Fraction(int(value.numerator), int(value.denominator))


def filter_joint_targets(ranges, centers, gram, residual, linear_image, raw_offset, p):
    inverse_gram = gram.inv()
    d = gram.nrows()
    inverse_image_basis = fmpz_mat(integer_rows(linear_image.hnf())[:d]).inv()
    real_count = 0
    attained = []
    for y in product(*ranges):
        raw = fmpz_mat([[p * t for t in y]])
        displacement = fmpq_mat(raw) - centers
        cost = rational((displacement * inverse_gram * displacement.transpose())[0, 0])
        if cost > residual:
            continue
        real_count += 1
        coords = (raw - raw_offset) * inverse_image_basis
        if all(c.denominator == 1 for c in coords.entries()):
            attained.append(y)
    return attained, real_count


def cut_pinned_child(rows, target, fiber, p, omega, cap, joint):
    offset, basis = fiber
    n = len(offset)
    lower_degree = len(rows) // 2
    mat = fmpz_mat(basis)
    projection = mat.transpose() * (mat * mat.transpose()).inv() * mat
    origin = fmpq_mat([offset])
    perpendicular = origin - origin * projection
    residual = cap - rational((perpendicular * perpendicular.transpose())[0, 0])
    if residual < 0:
        return None, {}, 0
    candidates = []
    tested, real, attained_count = 0, 0, 0
    for scale in range(1, 4 * n + 1):
        reading = relative_rows(scale, n, lower_degree, p, omega)
        m = fmpz_mat(reading)
        linear_image = mat * m.transpose()
        if linear_image.rank() != lower_degree:
            continue
        centers = perpendicular * m.transpose()
        gram = m * projection * m.transpose()
        ranges = [
            integer_interval(
                rational(centers[0, j]) / p, residual * rational(gram[j, j]) / p**2
            )
            for j in range(lower_degree)
        ]
        count = prod(len(r) for r in ranges)
        if joint:
            raw_offset = fmpz_mat([offset]) * m.transpose()
            payload, real_count = filter_joint_targets(
                ranges, centers, gram, residual, linear_image, raw_offset, p
            )
            tested += count
            real += real_count
            count = len(payload)
            attained_count += count
        else:
            payload = product(*ranges)
        candidates.append((count, scale, payload, reading))
    if not candidates:
        raise AssertionError("no strict lower-degree cut")
    size, scale, chosen, extra = min(candidates, key=lambda record: record[:2])
    if joint:
        print(
            "scale search: full-rank scales, box tuples, real-ellipsoid tuples, attained tuples",
            len(candidates),
            tested,
            real,
            attained_count,
        )
    prices = {}
    total = 0
    for y in chosen:
        new = solve_fiber([*rows, *extra], [*target, *y], p)
        if new is None:
            prices[y] = None
            continue
        assert len(new[1]) == n - len(rows) - lower_degree
        word, nodes = affine_minimum(*new)
        assert any(word) and evaluate(word, omega, p) == 0
        assert [sum(a * x for a, x in zip(row, word)) for row in [*rows, *extra]] == [
            p * t for t in [*target, *y]
        ]
        prices[y] = (energy(word), tuple(word))
        total += nodes
    assert len(prices) == size
    return scale, prices, total


def run_pinned_tower(n, d, p, omega, cap, scales, joint):
    visited = {}
    node_count = 0
    leaves = 0
    for s in scales:
        rows = relative_rows(s, n, d, p, omega)
        for target in [(0,) * d, (1,) + (0,) * (d - 1)]:
            fiber = solve_fiber(rows, target, p)
            if fiber is None:
                visited[s, target] = (None, {})
                continue
            scale, prices, nodes = cut_pinned_child(
                rows, target, fiber, p, omega, cap, joint
            )
            print(
                "pinned parent, next scale, target: price, nodes",
                (s, target),
                scale,
                [
                    (y, (None if price is None else price[0]))
                    for y, price in prices.items()
                ],
                nodes,
            )
            visited[s, target] = (scale, prices)
            node_count += nodes
            leaves += len(prices)
    witnesses = set()
    for _, prices in visited.values():
        for price in prices.values():
            if price is not None and price[0] <= cap:
                witnesses.add(price[1])
    print(
        "two cuts, literal rank-two target tuples, enumeration nodes, affordable witnesses",
        leaves,
        node_count,
        sorted(witnesses),
    )
    assert witnesses and all(energy(x) == 6 for x in witnesses)
    return visited, witnesses


def run():
    n, d, p, omega, cap = 8, 4, 337, 191, 6
    scales = select_pair(n, d, p, omega, cap)
    results = [
        run_pinned_tower(n, d, p, omega, cap, scales, joint) for joint in (False, True)
    ]
    total = 0
    optima = []
    for s in scales:
        rows = relative_rows(s, n, d, p, omega)
        for y in [(0,) * d, (1,) + (0,) * (d - 1)]:
            fiber = solve_fiber(rows, y, p)
            if fiber is None:
                print("scale, target, fiber", s, y, "empty")
                continue
            word, nodes = affine_minimum(*fiber)
            assert evaluate(word, omega, p) == 0 and any(word)
            assert [sum(a * x for a, x in zip(row, word)) for row in rows] == [
                p * t for t in y
            ]
            optima.append((energy(word), tuple(word)))
            print(
                "scale, target, minimum, witness, enumeration nodes",
                s,
                y,
                energy(word),
                word,
                nodes,
            )
            total += nodes
    best = min(q for q, _ in optima)
    print("minimum across all affine children, enumeration nodes", best, total)
    # Independent check through the optimum, after search and all fiber prices.
    shell = [
        x
        for e in range(1, best + 1)
        for x in physical_shell(n, e)
        if evaluate(x, omega, p) == 0
    ]
    assert len(shell) == 16 and all(energy(x) == best for x in shell)
    for visited, tower_witnesses in results:
        assert tower_witnesses <= set(shell)
        for (s, target), (scale, prices) in visited.items():
            rows = relative_rows(s, n, d, p, omega)
            for x in shell:
                if [sum(a * b for a, b in zip(x, row)) for row in rows] != [
                    p * t for t in target
                ]:
                    continue
                assert scale is not None
                raw = [
                    sum(a * b for a, b in zip(x, row))
                    for row in relative_rows(scale, n, d // 2, p, omega)
                ]
                assert all(v % p == 0 for v in raw)
                price = prices[tuple(v // p for v in raw)]
                assert price is not None and price[0] == best
    for q, word in optima:
        if q == best:
            assert word in shell
    print("native first shell, physical multiplicity", best, len(shell))


if __name__ == "__main__":
    run()
