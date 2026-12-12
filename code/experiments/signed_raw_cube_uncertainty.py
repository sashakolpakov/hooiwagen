"""Check negative signed fits on actual empty and occupied rounded cubes."""

from fractions import Fraction
from itertools import product

from auxiliary_invariant_cube_fibers import actual_cube
from joint_raw_target import brute_words
from overflow_regression_cuts import first_overflow, terminal_targets


def second_moment_bound(weights, degree):
    squares = [a * a for a in weights]
    total, largest = sum(squares), max(squares)
    assert total > 2 * degree * largest
    return Fraction((total - 2 * degree * largest) ** 2, 4 * total * (degree + 1))


def negative_pivots(matrix):
    changed = [[-Fraction(x) for x in row] for row in matrix]
    pivots = []
    for i in range(len(matrix)):
        pivot = changed[i][i]
        assert pivot > 0
        pivots.append(pivot)
        for j in range(i + 1, len(matrix)):
            for k in range(i + 1, len(matrix)):
                changed[j][k] -= changed[j][i] * changed[i][k] / pivot
    return pivots


def occupied():
    n, p, root, budget = 8, 113, 35, 5
    signs_sites = (1, 3, 5, 6, 7)
    raw = [(pow(root, i, p) + p // 2) % p - p // 2 for i in range(n)]
    weights = [raw[i] for i in signs_sites]
    degrees = []
    for word in brute_words(n, budget):
        energy = sum(x * x for x in word)
        if energy and not sum(x * a for x, a in zip(word, raw)) % p:
            degrees.append(energy)
    assert min(degrees) == budget and len(degrees) == 32

    scale, _, edges, _, width = first_overflow(raw, p, budget, budget)
    assert scale == 1 and width == 6
    state = (0, 0)
    for i, row in enumerate(edges):
        dest = {
            (source, digit): (target, error) for source, target, digit, error in row
        }
        if i in signs_sites:
            positive, negative = dest[state, 1], dest[state, -1]
            assert positive == (negative[0], -negative[1])
            state = positive[0]
        else:
            state, error = dest[state, 0]
            assert error == 0
    assert state == (budget, 0) and (state, p) in set(terminal_targets(edges, p, scale))

    feature_count = budget + 1
    clipped = [[0] * feature_count for _ in range(feature_count)]
    roles = [0, 0, 0]
    for signs in product((-1, 1), repeat=budget):
        delta = sum(a * s for a, s in zip(weights, signs)) - p
        guard = 1 if delta == 0 else 0 if abs(delta) <= 80 else -1
        roles[guard + 1] += 1
        row = (1, *signs)
        for i in range(feature_count):
            for j in range(feature_count):
                clipped[i][j] += guard * row[i] * row[j]
    assert roles == [19, 12, 1]
    pivots = negative_pivots(clipped)
    assert second_moment_bound(weights, 1) > 1
    print(
        f"occupied Q={scale} grade {budget}, {roles[2]} genuine in carry {p}, "
        f"{roles[1]} quiet misses, {roles[0]} penalized misses"
    )
    print(
        f"exact degree-one clipped signed Gram negative definite, min LDL pivot {min(pivots)}"
    )


def empty():
    n, sites = actual_cube()
    p = 105312291668557186697918027683670432318895095400549111254310978049
    root = 100565021806602599317774497773751139014431395937064296644601994449
    weights = [(pow(root, i, p) + p // 2) % p - p // 2 for i in sites]
    normalized = second_moment_bound(weights, 4) / p**2
    assert normalized > Fraction(1, 128)
    print(
        f"empty n={n} grade {len(sites)}, all degree-four normalized second moments "
        f"≥ {float(normalized):.9f}, uniformly over centers"
    )


if __name__ == "__main__":
    occupied()
    empty()
