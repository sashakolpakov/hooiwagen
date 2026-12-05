"""Read a native Gaussian line from intersections of a foreign reciprocal plane."""

from projective_edge_votes import (
    ONE,
    ZERO,
    N,
    ball,
    divide,
    inverse,
    price_flat,
    reduced,
    residue,
    slots,
    times,
)

CAP = 7

# These full-support foreign directions were identified by inspecting this
# previously studied fixture. The selector below receives only these probes.
PROBES = (
    (0, -1, 1, -1, 1, 0, -1, 1),
    (-1, 0, -1, 3, -2, -1, 1, 1),
)


def subtract(left, right):
    a, b, u = left
    c, d, v = right
    return reduced(a * v - c * u, b * v - d * u, u * v)


def normalize(values):
    pivot = next(value for value in values if value != ZERO)
    return tuple(divide(value, pivot) for value in values)


def reciprocal(values):
    return normalize(
        tuple(inverse(value) if value != ZERO else ZERO for value in values)
    )


def rotate(values):
    # Reciprocal coordinates rotate with the inverse Gaussian wrap unit.
    return times((0, -1, 1), values[-1]), *values[:-1]


def row_reduce(matrix):
    rows = [list(row) for row in matrix]
    pivots = []
    for col in range(len(rows[0])):
        target = len(pivots)
        for row in range(target, len(rows)):
            if rows[row][col] != ZERO:
                break
        else:
            continue
        rows[target], rows[row] = rows[row], rows[target]
        scale = inverse(rows[target][col])
        rows[target] = [times(value, scale) for value in rows[target]]
        for index, values in enumerate(rows):
            if index == target or values[col] == ZERO:
                continue
            scale = values[col]
            rows[index] = [
                subtract(x, times(scale, y)) for x, y in zip(values, rows[target])
            ]
        pivots.append(col)
    return rows, pivots


def intersection(left, right):
    rows, pivots = row_reduce(zip(*left, *right))
    dimension = 4 - len(pivots)
    if dimension != 1:
        return dimension, None
    free = next(j for j in range(4) if j not in pivots)
    coefficients = [ZERO] * 4
    coefficients[free] = ONE
    for row, col in enumerate(pivots):
        coefficients[col] = subtract(ZERO, rows[row][free])
    line = normalize(
        tuple(
            subtract(
                times(coefficients[0], a), subtract(ZERO, times(coefficients[1], b))
            )
            for a, b in zip(*left)
        )
    )
    if ZERO in line:
        return dimension, None
    return dimension, reciprocal(line)


def price(direction):
    labels = tuple((0, value) for value in direction)
    words, trials, completions = price_flat(labels, CAP)
    return set(words), trials, completions


def main():
    assert N == 8 and all(residue(word) for word in PROBES)
    prior = [price(normalize(slots(word))) for word in PROBES]
    assert all(not words for words, _, _ in prior)

    plane = tuple(reciprocal(slots(word)) for word in PROBES)
    translated = plane
    words = set()
    dimensions = []
    trials = completions = 0
    for shift in range(1, len(plane[0])):
        translated = tuple(rotate(vector) for vector in translated)
        dimension, direction = intersection(plane, translated)
        dimensions.append(dimension)
        if direction is None:
            continue
        found, pivots, tuples = price(direction)
        words.update(found)
        trials += pivots
        completions += tuples
        assert all(sum(x * x for x in word) == CAP for word in found)
        print(
            f"shift {shift}: Gaussian intersection rank {dimension}, {len(found)} hits"
        )

    reference = set()
    tested = 0
    for energy, word in ball(CAP):
        tested += 1
        if energy and not residue(word):
            assert energy == CAP
            reference.add(word)
    assert words <= reference and len(reference) == 16 and tested == 12369
    assert dimensions == [1, 0, 1] and len(words) == 8

    # Postcheck the stated generic coverage of the single written plane.
    generic = {
        word
        for word in reference
        if len(row_reduce(zip(*plane, reciprocal(slots(word))))[1]) == 2
    }
    assert generic == words
    assert trials == 42 and completions == 8
    print(
        f"Three translated planes tested. {trials} pivot trials, {completions} "
        f"completions, {len(words)} exact minima. Full audit: {tested} physical words."
    )


if __name__ == "__main__":
    main()
