"""Exact verification of the native fourth-contraction rotation span."""

from itertools import product
from math import isqrt

from cubic_excess_tensor import coefficient, energy, entries_through, orbit, translate
from sympy import Matrix


def lag_profile(word, lag):
    return tuple(value * coefficient(word, j + lag) for j, value in enumerate(word))


def image(word, values, offset):
    n = len(word)
    masked = tuple(value * (values[j] - values[(j + offset) % n]) for j, value in enumerate(word))
    return tuple(
        sum(reading * coefficient(word, j + lag) for j, reading in enumerate(masked))
        for lag in range(n)
    )


def rotate_space(space, offset):
    columns = [Matrix(translate(tuple(space[:, j]), offset, 1)) for j in range(space.cols)]
    return Matrix.hstack(*columns)


def intersection(first, second):
    columns = [
        first * relation[:first.cols, :]
        for relation in first.row_join(-second).nullspace()
    ]
    return Matrix.hstack(*columns) if columns else Matrix.zeros(first.rows, 0)


def solve_low_rank(space, grade, weights, prime):
    _, pivots = space.T.rref()
    reconstruction = space * space.extract(pivots, range(space.cols)).inv()
    radius = isqrt(grade)
    found = []
    for digits in product(range(-radius, radius + 1), repeat=space.cols):
        candidate = tuple(reconstruction * Matrix(digits))
        if any(x.q != 1 for x in candidate) or energy(candidate) != grade:
            continue
        word = tuple(map(int, candidate))
        if sum(a * b for a, b in zip(weights, word)) % prime == 0:
            found.append(word)
    return found


def audit(prime, root, ceiling, expected_final_ranks):
    n = 8
    weights = [pow(root, j, prime) for j in range(n)]
    source = [
        word for word in entries_through(n, ceiling)
        if any(word) and sum(a * b for a, b in zip(weights, word)) % prime == 0
    ]
    grade = min(map(energy, source))
    words = {word for word in source if energy(word) == grade}
    visited = set()
    final_ranks = set()
    while words - visited:
        reference = min(words - visited)
        visited.update(orbit(reference))
        support = {j for j, value in enumerate(reference) if value}
        modulus_period = [d for d in range(n) if {(j + d) % n for j in support} == support]
        a, values = next(
            (a, row)
            for a in range(n)
            if sum(row := lag_profile(reference, a)) % 2
        )
        columns = []
        for d in range(1, n):
            vector = image(reference, values, d)
            assert sum(w * v for w, v in zip(weights, vector)) % prime == 0
            columns.append(Matrix(vector))
        space = Matrix.hstack(*Matrix.hstack(*columns).columnspace())
        assert space.cols == len(support)
        old = space
        path = [space.cols]
        while True:
            for d in range(1, n):
                new = intersection(space, rotate_space(old, d))
                if 0 < new.cols < space.cols:
                    space = new
                    path.append(space.cols)
                    break
            else:
                break
        assert space.cols == len(modulus_period) and space.cols in expected_final_ranks
        final_ranks.add(space.cols)
        found = solve_low_rank(space, grade, weights, prime)
        assert found and set(found) <= words
        assert any(candidate in orbit(reference) for candidate in found)
        print(f"p={prime} grade={grade} odd_lag={a} span_path={path} "
              f"period={modulus_period} exact_slice_words={len(found)}")
    assert final_ranks == expected_final_ranks
    print(f"p={prime} audited_minima={len(words)} final_ranks={sorted(final_ranks)}")


if __name__ == "__main__":
    audit(337, 191, 6, {1})
    audit(449, 349, 7, {1, 2})
    audit(881, 767, 7, {1})
