#!/usr/bin/env python3
"""Compare a shared native exterior with its signed even-rotation orbit."""

from collections import Counter
from fractions import Fraction
from itertools import product

import numpy as np

from flag_conditioned_first_place import basis, first_place, rank_columns


def multiply(left, right):
    """F9 = F3[t]/(t^2+t-1)."""
    a, b = left
    c, d = right
    return ((a*c + b*d) % 3, (a*d + b*c - b*d) % 3)


def rotate(vector, power):
    result = np.asarray(vector).copy()
    for _ in range(power):
        result = np.r_[-result[-1], result[:-1]]
    return result


def trace_hash(vector):
    pairs = first_place(vector).reshape(-1, 2)
    return tuple(map(int, pairs.sum(axis=0) % 3))


def shared_exterior():
    # q<5 gives at most four signed units or one doubled unit. At 2
    # distinct signed units cannot cancel as integers or reach modulus 17.
    records = []
    for exterior, inside in product((-1, 1), (-1, 0, 1)):
        word = (19*exterior + 17*inside, -exterior, 0, 0)
        assert sum(c*2**i for i, c in enumerate(word)) % 17 == 0
        records.append((int(first_place(word)[0]), exterior, sum(c*c for c in word)))
    successes = [{out for label, out, energy in records if label == c and energy == 5}
                 for c in (1, 2)]
    assert successes == [{-1}, {1}]
    assert all(sum(label == c for label, _, _ in records) == 2 for c in range(3))
    print("shared-exterior native control", records,
          "ground fractions 1/2, 1/2; joint 0")


def symmetrized_exterior():
    n, p, omega = 8, 17, 3
    inner, outer = basis(n, p, omega)
    rows, keys = [], []
    for row in inner:
        key = first_place(row)
        if rank_columns(keys + [key], n // 2) > len(keys):
            rows.append(row)
            keys.append(key)
    assert len(rows) == 2
    assert rank_columns([trace_hash(row) for row in rows], 2) == 2
    scalar = (0, 1)
    scalars = [(1, 0)]
    for _ in range(1, n):
        scalars.append(multiply(scalars[-1], scalar))
    assert len(set(scalars)) == 8 and multiply(scalars[-1], scalar) == (1, 0)
    target_counts = Counter()
    good_counts = Counter()
    target_ground = Counter()
    coupled = Counter()
    hash_checks = 0
    for j, sign, k, l in product(range(len(outer)), (-1, 1), (-1, 0, 1), (-1, 0, 1)):
        word = sign*outer[j] + k*rows[0] + l*rows[1]
        weight = 2**((k == 0) + (l == 0))
        assert sum(int(x)*pow(omega, i, p) for i, x in enumerate(word)) % p == 0
        key = trace_hash(word)
        for turn, multiplier in enumerate(scalars):
            rotated = rotate(word, 2*turn)
            label = trace_hash(rotated)
            assert label == multiply(key, multiplier)
            hash_checks += 1
            energy = int(rotated @ rotated)
            target_counts[label] += weight
            good_counts[label] += 1
            if energy == 3:
                target_ground[label] += weight
            if label == (1, 0):
                transports = [rotate(rotated, 2*s) for s in range(n)]
                assert [trace_hash(x) for x in transports] == scalars
                # Same affine child up to its specified even rotation.
                assert all(np.array_equal(x[1::2], rotate(rotated[1::2], s))
                           for s, x in enumerate(transports))
                coupled[all(int(x @ x) == 3 for x in transports)] += 1
    assert sum(good_counts.values()) == 576 and sum(target_counts.values()) == 1024
    assert all(good_counts[c] == 64 for c in scalars)
    assert len({target_counts[c] for c in scalars}) == 1
    success = Fraction(coupled[True], sum(coupled.values()))
    true = Fraction(target_ground[scalars[0]], target_counts[scalars[0]])
    post_good = Fraction(good_counts[scalars[0]], target_counts[scalars[0]])
    assert success == Fraction(1, 8)
    # Separate original-shell check through 3, including all sites.
    native = Counter()
    for digits in product((-1, 0, 1), repeat=n):
        energy = sum(v*v for v in digits)
        if 0 < energy <= 3 and sum(v*pow(omega, i, p) for i, v in enumerate(digits)) % p == 0:
            native[energy] += 1
    assert min(native) == 3
    print("native n8/p17 original shell", dict(native), "base words", 72,
          "rotated records", hash_checks, "physical and flag weighted paths", 1024)
    print("eight transported nonzero labels", scalars,
          "good conditional #ground/#total", coupled[True], sum(coupled.values()),
          "true conditional ground mass", true, "posterior full rank", post_good)
    print("rank herald", Fraction(9, 16), "preherald all-eight ground mass",
          Fraction(9, 16)*success)
    # Every F9-linear map F9^2 -> F9, compared to the F3-dual formula.
    field = list(product(range(3), repeat=2))
    weighted_defect = 0
    for a, _b in product(field, repeat=2):
        images = [multiply(a, tuple(map(int, k[:2]))) for k in keys]
        for mask in range(4):
            active = [value for i, value in enumerate(images) if (mask >> i) & 1]
            weighted_defect += 3**len(active)*(3**(2-rank_columns(active, 2))-1)
    defect = Fraction(weighted_defect, 81*16)
    assert defect == (9-1)*Fraction(1, 2)**2
    print("F9-linear maps / mask evaluations", 81, 324, "mean rank defect", defect)


if __name__ == "__main__":
    shared_exterior()
    symmetrized_exterior()
