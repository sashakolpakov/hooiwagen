"""Exact packed Frobenius-root recovery on the fixed two-track cube."""

from collections import Counter
from itertools import combinations, product
from math import isqrt
from hashlib import sha256
import json


P = 37
CAP = 8
I_MOD_P = -6 % P  # pi = 6+i, and xi^4 = i
EIGENVALUES = tuple(pow(I_MOD_P, j, P) for j in range(4))
ZERO = (0,) * 4


def mul_residue(x, y):
    """Multiply in F_37[T]/(T^4+6)."""
    result = [0] * 4
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            power = i + j
            result[power % 4] += a * b * (I_MOD_P if power >= 4 else 1)
    return tuple(c % P for c in result)


def frobenius(x):
    return tuple(a * eigen % P for a, eigen in zip(x, EIGENVALUES))


def inverse_residue(x):
    conjugate = frobenius(x)
    numerator = conjugate
    for _ in range(2):
        conjugate = frobenius(conjugate)
        numerator = mul_residue(numerator, conjugate)
    norm = mul_residue(x, numerator)
    assert norm[0] and norm[1:] == (0, 0, 0)
    scalar = pow(norm[0], -1, P)
    return tuple(c * scalar % P for c in numerator)


def distinct_roots():
    # Enumerate every kernel, including repetitions across lambda, before union.
    inverse_words = set()
    kernel_sizes = {}
    for scalar in range(P):
        diagonal = [(e - scalar) * (e - 1) % P for e in EIGENVALUES]
        choices = [range(P) if coeff == 0 else (0,) for coeff in diagonal]
        count = 0
        for word in product(*choices):
            inverse_words.add(word)
            count += 1
        kernel_sizes[scalar] = count
    roots = {inverse_residue(word) for word in inverse_words if word != ZERO}
    assert len(roots) == len(inverse_words) - 1
    roots.add(ZERO)
    return roots, kernel_sizes


def round_over_p(numerator):
    # P odd, hence an exact integer numerator cannot give a half tie.
    return (2 * numerator + P) // (2 * P)


def decode_residue(word):
    # Start with the integral lift having zero imaginary Gaussian coordinates.
    # Its quotient by 6+i has coordinates (6a/37, -a/37).
    real, imag = [], []
    for a in word:
        u, v = round_over_p(6 * a), round_over_p(-a)
        real.append(a - 6 * u + v)
        imag.append(-u - 6 * v)
    assert tuple((a + I_MOD_P * b) % P for a, b in zip(real, imag)) == word
    return tuple(real + imag)


def gadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def gsub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def gmul(x, y):
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c)


def times_i(x):
    return (-x[1], x[0])


def gaussian_feature_rank(z):
    """Rank of z, sigma(z), z*sigma(z) over Q(i) by Gaussian integer minors."""
    x = list(zip(z[:4], z[4:]))
    y = list(x)
    for j in range(4):
        for _ in range(j):
            y[j] = times_i(y[j])
    xy = [(0, 0)] * 4
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            coeff = gmul(a, b)
            if i + j >= 4:
                coeff = times_i(coeff)
            pos = (i + j) % 4
            xy[pos] = gadd(xy[pos], coeff)
    rows = list(zip(x, y, xy))
    two_by_two = {}
    for i, j in combinations(range(4), 2):
        for a, b in combinations(range(3), 2):
            two_by_two[i, j, a, b] = gsub(
                gmul(rows[i][a], rows[j][b]), gmul(rows[j][a], rows[i][b])
            )
    for i, j, k in combinations(range(4), 3):
        term0 = gmul(two_by_two[i, j, 0, 1], rows[k][2])
        term1 = gmul(two_by_two[i, j, 0, 2], rows[k][1])
        term2 = gmul(two_by_two[i, j, 1, 2], rows[k][0])
        if gadd(gsub(term0, term1), term2) != (0, 0):
            return 3
    if any(v != (0, 0) for v in two_by_two.values()):
        return 2
    return int(any(z))


def integral_ball(dimension, cap):
    if dimension == 0:
        yield ()
        return
    for first in range(-isqrt(cap), isqrt(cap) + 1):
        for rest in integral_ball(dimension - 1, cap - first * first):
            yield (first,) + rest


def pack(source):
    return tuple(a for pair in zip(source[:4], source[4:]) for a in pair)


def unpack(z):
    return z[::2] + z[1::2]


def grade(x):
    return sum(a * a for a in x)


def main():
    # A root of T^4+6 has order 16, and ord_16(37)=4.
    assert (P % 16, I_MOD_P**2 % P, pow(P, 2, 16), pow(P, 4, 16)) == (5, 36, 9, 1)
    assert 4 * CAP < P
    roots, kernel_sizes = distinct_roots()
    found = set()
    rejected_cap = rejected_rank = 0
    for word in roots:
        z = decode_residue(word)
        if grade(z) > CAP:
            rejected_cap += 1
            continue
        if gaussian_feature_rank(z) == 3:
            rejected_rank += 1
            continue
        source = unpack(z)
        assert pack(source) == z and grade(source) == grade(z)
        assert source not in found
        found.add(source)

    reference = set()
    reference_ranks = Counter()
    for source in integral_ball(8, CAP):
        rank = gaussian_feature_rank(pack(source))
        reference_ranks[rank] += 1
        if rank < 3:
            reference.add(source)
    assert reference == found
    dense = (1,) * 8
    assert unpack(dense) in found and grade(dense) == CAP
    assert gaussian_feature_rank(dense) == 2
    minimum = min(grade(x) for x in found if any(x))
    output = {
        "source_degree": 4, "source_rank": 2, "packed_degree": 8, "cap": CAP, "p": P,
        "frobenius_eigenvalues": EIGENVALUES,
        "kernel_sizes_distribution": dict(sorted(Counter(kernel_sizes.values()).items())),
        "exceptional_lambda_for_dimension_two": [k for k, v in kernel_sizes.items() if v == P**2],
        "kernel_members_with_repeats": sum(kernel_sizes.values()),
        "distinct_residue_roots_including_zero": len(roots),
        "gaussian_roundings": len(roots), "rejected_above_cap": rejected_cap,
        "rejected_by_exact_rank_inside_cap": rejected_rank,
        "all_reference_words": sum(reference_ranks.values()),
        "reference_ranks": dict(sorted(reference_ranks.items())),
        "retained_signed_words_by_grade": dict(sorted(Counter(map(grade, found)).items())),
        "retained_count_including_zero": len(found), "least_nonzero_grade": minimum,
        "retained_signed_first_shell": sum(grade(x) == minimum for x in found),
        "dense_packed_word": dense, "dense_feature_rank": 2, "dense_source": unpack(dense),
        "complete_source_set_matches": True,
        "source_set_sha256": sha256(json.dumps(sorted(found),separators=(",",":")).encode()).hexdigest(),
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
