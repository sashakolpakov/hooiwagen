"""Compare the centered-correction search with full balls for all 128 unit seams."""

from collections import Counter, defaultdict
from itertools import product
from math import isqrt

DEGREE = 4
MODULUS = 4
CAP = 1024
ZERO = (0,) * DEGREE


def norm_squared(word):
    return sum(c * c for c in word)


def ball_points(dimension, radius_squared):
    if dimension == 0:
        yield ()
        return
    radius = isqrt(radius_squared)
    for a in range(-radius, radius + 1):
        for tail in ball_points(dimension - 1, radius_squared - a * a):
            yield (a,) + tail


def second_cost(y):
    rotation = (-y[-1],) + y[:-1]
    return 64 * norm_squared(y) + 2 * sum(a * b for a, b in zip(y, rotation))


def residue(y):
    return tuple(a % MODULUS for a in y)


def product_residue(u, x):
    values = [0] * DEGREE
    for i, a in enumerate(u):
        for j, b in enumerate(x):
            degree = i + j
            values[degree % DEGREE] += a * b if degree < DEGREE else -a * b
    return residue(values)


def full_projected_balls():
    by_residue = defaultdict(list)
    # The signed cyclic shift has norm one, so q_2 >= (64-2)||y||^2.
    for y in ball_points(DEGREE, CAP // 62):
        cost = second_cost(y)
        if cost <= CAP:
            by_residue[residue(y)].append((cost, y))
    return by_residue


def correction_balls():
    corrections = list(ball_points(DEGREE, 8))
    by_residue = defaultdict(list)
    for r in product(range(MODULUS), repeat=DEGREE):
        b = tuple(a if 2 * a < MODULUS else a - MODULUS for a in r)
        for z in corrections:
            y = tuple(a + MODULUS * c for a, c in zip(b, z))
            cost = second_cost(y)
            if cost <= CAP:
                by_residue[r].append((cost, y))
    return by_residue


def first_shell(seam, first_projection, second_by_residue):
    best, ties = CAP, set()
    for x in first_projection:
        qx = 256 * norm_squared(x)
        for qy, y in second_by_residue[product_residue(seam, x)]:
            if x == ZERO and y == ZERO:
                continue
            cost = qx + qy
            if cost < best:
                best, ties = cost, set()
            if cost == best:
                ties.add((x, y))
    return best, ties


def main():
    full, corrected = full_projected_balls(), correction_balls()
    residues = list(product(range(MODULUS), repeat=DEGREE))
    for r in residues:
        assert set(full[r]) == set(corrected[r])
    first_projection = list(ball_points(DEGREE, CAP // 256))
    grades = Counter()
    for seam in residues:
        # Z/4[X]/(X^4+1) is local, with residue field F_2 at X=1.
        if sum(seam) % 2 == 0:
            continue
        expected = first_shell(seam, first_projection, full)
        actual = first_shell(seam, first_projection, corrected)
        assert actual == expected and actual[1]
        grades[actual[0]] += 1
    assert sum(grades.values()) == 128 and len(grades) > 1
    print("All 128 unit seams and all first-shell ties agree.")
    print("Scaled first grade and number of seams:", sorted(grades.items()))


if __name__ == "__main__":
    main()
