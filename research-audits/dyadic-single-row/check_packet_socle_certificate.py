"""Verify two post-chart packet-code minimum calculations at p = 257."""

from collections import Counter
from math import isqrt


PRIME = 257
LOWER_DEGREE = 8
PACKETS = 8
UPPER_ROOT = 42
FREQUENCY_STEP = 4


def check_polynomial(roots):
    coefficients = [1]
    for root in roots:
        product = [0] * (len(coefficients) + 1)
        for power, coefficient in enumerate(coefficients):
            product[power] -= root * coefficient
            product[power + 1] += coefficient
        coefficients = [value % PRIME for value in product]
    return coefficients


def packet_counts(cap):
    """Count lower coefficient words by (residue at eta = 2, squared grade)."""
    counts = Counter({(0, 0): 1})
    for power in range(LOWER_DEGREE):
        next_counts = Counter()
        for (residue, grade), multiplicity in counts.items():
            coefficient_bound = isqrt(cap - grade)
            for coefficient in range(-coefficient_bound, coefficient_bound + 1):
                next_grade = grade + coefficient**2
                next_residue = (residue + coefficient * 2**power) % PRIME
                next_counts[next_residue, next_grade] += multiplicity
        counts = next_counts
    return counts


def count_nonzero_pair_grades(counts, relation, cap):
    result = Counter()
    for right in range(1, PRIME):
        left = -relation * right % PRIME
        for left_grade in range(cap + 1):
            for right_grade in range(cap + 1 - left_grade):
                total_grade = left_grade + right_grade
                result[total_grade] += counts[left, left_grade] * counts[right, right_grade]
    return [result[grade] for grade in range(cap + 1)]


def main():
    assert pow(UPPER_ROOT, PACKETS, PRIME) == 2
    assert pow(UPPER_ROOT, 64, PRIME) == PRIME - 1
    assert pow(FREQUENCY_STEP, 4, PRIME) == PRIME - 1
    roots = [UPPER_ROOT * pow(FREQUENCY_STEP, j, PRIME) % PRIME for j in range(PACKETS)]
    counts = packet_counts(5)
    lower_grades = [counts[0, grade] for grade in range(6)]
    assert lower_grades == [1, 0, 0, 0, 0, 16]

    consecutive = check_polynomial(roots[:5])
    assert consecutive == [228, 199, 4, 26, 70, 1]
    print("Five consecutive checks: minimum 5, ties", PACKETS * lower_grades[5])

    even_roots = roots[::2]
    relation = pow(UPPER_ROOT, 4, PRIME)
    assert check_polynomial(even_roots) == [-relation % PRIME, 0, 0, 0, 1]
    for point in even_roots:
        assert (1 - pow(point, 12, PRIME) + pow(point, 44, PRIME)) % PRIME == 0
    pair_grades = count_nonzero_pair_grades(counts, relation, 3)
    assert pair_grades == [0, 0, 0, 32]
    print("Four even-indexed checks: minimum 3, ties", (PACKETS // 2) * pair_grades[3])


if __name__ == "__main__":
    main()
