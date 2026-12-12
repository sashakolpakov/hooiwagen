"""Exact standard-library shell and ideal-relation certificate for a degree-32 example."""

from itertools import combinations, product
from math import isqrt


N = 32


def evaluation(word, root, modulus):
    result = 0
    for coefficient in reversed(word):
        result = (result * root + coefficient) % modulus
    return result


def field_norm(word):
    # In R_{2d}/R_d, the norm of a(X^2)+X b(X^2) is a(Y)^2-Y b(Y)^2.
    while len(word) > 1:
        d = len(word) // 2
        folded = [0] * d
        for offset, part in enumerate((word[::2], word[1::2])):
            for j, first in enumerate(part):
                for k, second in enumerate(part):
                    quotient, position = divmod(j + k + offset, d)
                    sign = -1 if (offset + quotient) % 2 else 1
                    folded[position] += sign * first * second
        word = folded
    return word[0]


def weighted_correction(word):
    # Coefficient of the perturbation when the metric denominator is 100*n.
    shifted = list(word)
    correction = 0
    for lag in range(1, len(word) // 2):
        shifted = [-shifted[-1], *shifted[:-1]]
        odd_part = lag // (lag & -lag)
        sign = -1 if odd_part % 4 == 1 else 1
        correction += 2 * sign * sum(x * y for x, y in zip(shifted, word))
    return correction


def check(p, root, certificate, root_193, norm, expected_corrections, outside):
    assert all(p % j for j in range(2, isqrt(p) + 1))
    assert pow(root, N, p) == p - 1 and pow(root_193, N, 193) == 192
    subgroup = {pow(root, j, p) for j in range(2 * N)}
    assert len(subgroup) == 2 * N and not any((x + 1) % p in subgroup for x in subgroup)
    witness = [0] * N
    for j, value in certificate:
        witness[j] = value
    assert evaluation(witness, root, p) == evaluation(witness, root_193, 193) == 0
    assert field_norm(witness) == norm

    powers = [pow(root, j, p) for j in range(N)]
    correction_counts = {}
    first_support = {}
    for positions in combinations(range(N), 4):
        for signs in product((1, -1), repeat=3):
            all_signs = (1,) + signs
            if sum(a * powers[j] for a, j in zip(all_signs, positions)) % p:
                continue
            word = [0] * N
            for j, a in zip(positions, all_signs):
                word[j] = a
            correction = weighted_correction(word)
            correction_counts[correction] = correction_counts.get(correction, 0) + 2
            first_support.setdefault(correction, tuple(zip(positions, all_signs)))
    # The other partition of 4 is one coefficient ±2, never a native word.
    assert correction_counts == expected_corrections
    residues = set(range(1, p))
    best = [N * p**2, 0]
    cosets = 0
    while residues:
        t = min(residues)
        residues.difference_update((t * x) % p for x in subgroup)
        center = [(t * x + p//2) % p - p//2 for x in powers]
        cost = sum(x*x for x in center)
        best = min(best, [cost, t])
        cosets += 1
    assert cosets == (p - 1) // (2*N) and best == outside and best[0] > p*p
    print(f'p={p} root={root} N(class witness)={norm} ternary_count=0')
    print(f'primal min=4 count={sum(correction_counts.values())} dense corrections={dict(sorted(correction_counts.items()))}')
    print(f'representatives={dict(sorted(first_support.items()))}')
    print(f'dual min=1 count={2*N} least nonintegral cost={best[0]}/{p*p}, {cosets} signed rotation classes')


def main():
    p = 25153
    check(p, 11292, [(0,1),(1,1),(4,-1),(29,-1)], 94, 2**5 * 193 * p,
          {-4:64}, [976716143,33])
    assert 1883**16 < p * 1000**16 < 1884**16
    assert 1883 * 99 > 1735 * 101 and 4 * 1000**2 * 99 > 1735 * 1884 * 101
    p = 7489
    assert pow(94, 13, 193) == 104
    check(p, 14, [(0,1),(3,1),(4,1),(9,1),(19,-1)], 104, 193 * p,
          {-2:64, 0:64}, [89942890,27])
    assert 1746**16 < p * 1000**16 < 1747**16
    assert 1746 * 999 > 1735 * 1001 and 4 * 1000**2 * 999 > 1735 * 1747 * 1001


if __name__ == '__main__':
    main()
