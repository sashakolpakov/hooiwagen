"""Compare the integer sector count with native enumeration on a unary graph."""

from collections import Counter
from itertools import product
from math import isqrt


def rotate(word):
    return (-word[-1],) + word[:-1]


def inverse_rotate(word):
    return word[1:] + (-word[0],)


def add(left, right):
    return tuple(a + b for a, b in zip(left, right))


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def replay(n, cap, row):
    # M=(1+X)/2 and the defect is (1+X)x-2z. Use one common box for every cap.
    radius = isqrt(cap)
    slacks = list(product(range(-radius, radius + 1), repeat=n))
    ambient, native, sector = Counter(), Counter(), Counter()
    readings = {}
    for x in product(range(-radius, radius + 1), repeat=n):
        grade = dot(x, x)
        if not 0 < grade <= cap:
            continue
        numerator = add(x, rotate(x))
        native[grade] += all(value % 2 == 0 for value in numerator)
        ambient[grade] += len(slacks)
        for z in slacks:
            w = tuple(a - 2 * b for a, b in zip(numerator, z))
            if w not in readings:
                readings[w] = dot(row, w)
            sector[grade] += readings[w] > 0 and dot(row, inverse_rotate(w)) < 0

    # These rounded rows have error <1 per coordinate at scale 10**6.
    # Check even this conservative error cannot reverse any nonzero reading.
    for w, reading in readings.items():
        if any(w):
            assert abs(reading) > sum(map(abs, w))
    cumulative = 0
    for grade in range(1, cap + 1):
        assert ambient[grade] - 2 * n * sector[grade] == native[grade]
        cumulative += native[grade]
        ambient_bit = (isqrt(grade) + (n - 1) * isqrt(grade // 2)) % 2
        cumulative_sector = sum(sector[k] for k in range(1, grade + 1))
        assert (ambient_bit - cumulative_sector) % 2 == cumulative // (2 * n) % 2
    return [native[k] for k in range(1, cap + 1)]


if __name__ == "__main__":
    print("n=2", replay(2, 6, (866025, 500000)))
    print("n=4", replay(4, 6, (866025, 965926, 500000, -258819)))
