"""Replay the degree-64 rank-two example with exact integer arithmetic."""

from itertools import combinations, product
from math import isqrt


DEGREE = 64
SEAM_PRIME = 769
SEAM_ROOT = 215


def check_split_root(prime, root):
    assert prime > 2 and all(prime % d for d in range(2, isqrt(prime) + 1))
    assert pow(root, DEGREE, prime) == prime - 1


def rotate(word):
    return (-word[-1], *word[:-1])


def source_shell_through_three(prime, root):
    check_split_root(prime, root)
    powers = [pow(root, i, prime) for i in range(DEGREE)]
    # In a nonintegral word, the reduction of p*x is supported at the
    # reciprocal site in evaluation coordinates. Fourier inversion gives
    # coefficients s*root**i, with the invertible factor 1/n absorbed in s.
    fractional_lower_bound = min(
        sum(((s * a + prime // 2) % prime - prime // 2) ** 2 for a in powers)
        for s in range(1, prime)
    )
    assert fractional_lower_bound > 3 * prime**2

    words = set()
    for weight in range(1, 4):
        for positions in combinations(range(DEGREE), weight):
            for signs in product((-1, 1), repeat=weight):
                if sum(s * powers[i] for i, s in zip(positions, signs)) % prime:
                    continue
                word = [0] * DEGREE
                for i, s in zip(positions, signs):
                    word[i] = s
                words.add(tuple(word))
    return words, fractional_lower_bound


def main():
    check_split_root(SEAM_PRIME, SEAM_ROOT)
    low, low_bound = source_shell_through_three(1153, 1096)
    high, high_bound = source_shell_through_three(10369, 4379)
    seed = [0] * DEGREE
    seed[0], seed[3], seed[12] = 1, -1, 1
    current = tuple(seed)
    orbit = set()
    for _ in range(2 * DEGREE):
        orbit.add(current)
        current = rotate(current)
    assert len(orbit) == 128 and low == orbit and not high

    seam_powers = [pow(SEAM_ROOT, i, SEAM_PRIME) for i in range(DEGREE)]
    for word in low:
        assert sum(a * b for a, b in zip(word, seam_powers)) % SEAM_PRIME == 0
        assert (1153 * sum(word)) % 2 == 1
    # Both projected arms have minimum at least three, so a word of grade
    # three in the glued lattice lies entirely in one arm.
    for name, source in (("higher minimum", high), ("tied minimum", low)):
        odd_tag_count = len(orbit)
        even_source_count = len(source)
        print(name, "odd:", odd_tag_count, "even:", even_source_count,
              "total:", odd_tag_count + even_source_count)
    print("Fractional lower-bound numerators:", low_bound, high_bound)


if __name__ == "__main__":
    main()
