"""Audit normalized threshold dependencies in original physical coordinates."""

from itertools import combinations
from math import gcd, lcm

from flint import fmpz_mat
from foreign_pair_field_line import CAP, POWERS, N, P, ball, residue


def threshold_rows(row_count):
    order = sorted(range(N), key=POWERS.__getitem__, reverse=True)
    row = list(POWERS)
    for step in range(N + 1):
        offsets = range(0, N, N // row_count)
        yield [
            [row[(j + offset) % N] * (-1 if j + offset >= N else 1) for j in range(N)]
            for offset in offsets
        ]
        if step < N:
            row[order[step]] -= P


def primitive(vector):
    vector = [int(v) for v in vector]
    content = gcd(*vector)
    assert content > 0
    return [value // content for value in vector]


def full_bases(matrix):
    r = len(matrix)
    for slots in combinations(range(N), r):
        basis = fmpz_mat([[row[j] for j in slots] for row in matrix])
        if not basis.det():
            continue
        columns = fmpz_mat(matrix)
        coordinates = basis.solve(columns)
        yield slots, coordinates


def dependencies(matrix):
    for size in range(2, len(matrix) + 2):
        for slots in combinations(range(N), size):
            cut = fmpz_mat([[row[j] for j in slots] for row in matrix])
            relations, nullity = cut.nullspace()
            for col in range(nullity):
                relation = primitive(relations[i, col] for i in range(len(slots)))
                word = [0] * N
                for j, digit in zip(slots, relation):
                    word[j] = digit
                yield word


def audit(matrix):
    rank = fmpz_mat(matrix).rank()
    assert rank == len(matrix)
    charts = fundamental = dependency_count = 0
    smallest_height = None
    largest_height = 0
    for slots, coordinates in full_bases(matrix):
        charts += 1
        for j in range(N):
            if j in slots:
                continue
            c = [coordinates[i, j] for i in range(rank)]
            denominator = lcm(*(int(v.denominator) for v in c))
            word = [0] * N
            word[j] = denominator
            for index, value in zip(slots, c):
                word[index] = -int(denominator * value)
            assert gcd(*word) == 1 and not residue(word)
            height = max(map(abs, word))
            assert height > 1
            smallest_height = (
                height if smallest_height is None else min(smallest_height, height)
            )
            largest_height = max(largest_height, height)
            fundamental += 1
    for word in dependencies(matrix):
        assert not residue(word) and max(map(abs, word)) > 1
        dependency_count += 1
    assert charts > 0 and smallest_height is not None
    return charts, fundamental, dependency_count, smallest_height, largest_height


def main():
    distances = [q for q, word in ball(CAP) if q and not residue(word)]
    assert distances == [7] * 16
    expected = {
        1: ([72, 504, 252], (5, 880)),
        2: ([252, 1512, 504], (4, 716)),
        4: ([626, 2504, 508], (2, 1921)),
    }
    for r, expected_result in expected.items():
        stats = [audit(matrix) for matrix in threshold_rows(r)]
        counts = [sum(row[j] for row in stats) for j in range(3)]
        bounds = min(row[3] for row in stats), max(row[4] for row in stats)
        assert len(stats) == N + 1 and bounds[0] > 1 and CAP > r + 1
        assert (counts, bounds) == expected_result
        print(
            f"Rank {r}, nine thresholds: charts, fundamental, all dependencies {counts}; heights {bounds}"
        )
    print(
        f"Original independent check: {len(distances)} minima at squared length {CAP}."
    )


if __name__ == "__main__":
    main()
