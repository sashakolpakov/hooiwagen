"""Verify a foreign reciprocal minor at an independently checked native grade."""

from collections import defaultdict
from math import prod

from balanced_split_shell_count import integer_ball
from flint import nmod_mat
from foreign_pair_field_line import CAP, POWERS, N, P

CERT_PRIME = 65537


def centered(value):
    return (value + P // 2) % P - P // 2


def raw_half_keys(weights, grade):
    keys = {}
    for energy, word in integer_ball(len(weights), grade):
        if energy == grade:
            raw = sum(a * b for a, b in zip(weights, word))
            keys.setdefault(raw % P, raw)
    return sorted(keys.values())


def bins(keys):
    parts = defaultdict(list)
    for value in keys:
        parts[4 * value // P].append(value)
    return parts.values()


def foreign_rectangle(left, right):
    best = [], []
    for rows in bins(left):
        for cols in bins(right):
            low, high = rows[0] - cols[-1], rows[-1] - cols[0]
            root = -(-low // P) * P
            candidates = [(rows, cols)] if root > high else []
            if root <= high:
                for pivot in rows + [y + root for y in cols]:
                    low_rows = [x for x in rows if x < pivot]
                    high_rows = [x for x in rows if x >= pivot]
                    low_cols = [y for y in cols if y + root < pivot]
                    high_cols = [y for y in cols if y + root >= pivot]
                    candidates.extend([(low_rows, high_cols), (high_rows, low_cols)])
            for a, b in candidates:
                if min(len(a), len(b)) > min(map(len, best)):
                    best = a, b
    return best


def main():
    weights = tuple(centered(value) for value in POWERS)
    minimum = min(
        energy
        for energy, word in integer_ball(N, CAP)
        if energy and sum(a * b for a, b in zip(weights, word)) % P == 0
    )
    assert minimum == CAP == 7
    left = raw_half_keys(weights[: N // 2], minimum // 2)
    right = raw_half_keys(tuple(-w for w in weights[N // 2 :]), (minimum + 1) // 2)
    rows, cols = foreign_rectangle(left, right)
    size = min(len(rows), len(cols))
    assert size > 0
    rows, cols = rows[:size], cols[:size]
    assert all((a - b) % P for a in rows for b in cols)
    assert len({(a - b) // P for a in rows for b in cols}) == 1
    denominators = [
        [prod((a - b - P * j) ** 2 for j in range(-minimum, minimum + 1)) for b in cols]
        for a in rows
    ]
    for shift in (0, 1, 31):
        matrix = [
            [pow(value + shift, -1, CERT_PRIME) for value in row]
            for row in denominators
        ]
        assert nmod_mat(matrix, CERT_PRIME).rank() == size

    right_labels = {b % P for b in right}
    harmonic_rows = [a for a in left if a % P not in right_labels]
    harmonic_matrix = [[pow((a - b) ** 2, -1, P) for b in right] for a in harmonic_rows]
    harmonic_rank = nmod_mat(harmonic_matrix, P).rank()
    assert harmonic_rank == min(len(harmonic_rows), len(right))
    print(f"n={N}, p={P}, minimum={minimum}, half keys={len(left)},{len(right)}")
    print(f"raw reciprocal minor rank={size} modulo {CERT_PRIME} at shifts 0, 1, 31")
    print(f"three-harmonic reciprocal minor rank={harmonic_rank} modulo {P}")


if __name__ == "__main__":
    main()
