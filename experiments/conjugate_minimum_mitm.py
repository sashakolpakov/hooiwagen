"""Verify the complete degree-16 shell without lattice reduction."""
from collections import Counter, defaultdict
from math import isqrt

P = 2017
ROOT = 500
DEGREE = 16
CAP = 14
F = (0, 2, 0, 0, -1, 0, 0, 1, 2, 0, 1, 1, -1, -1, 0, 0)


def half_words(positions):
    columns = [(pow(ROOT, k, P), pow(ROOT, -k, P)) for k in positions]

    def visit(j, remaining, a, b, word):
        if j == len(columns):
            yield (a % P, b % P), CAP - remaining, word
            return
        ca, cb = columns[j]
        limit = isqrt(remaining)
        for digit in range(-limit, limit + 1):
            yield from visit(j + 1, remaining - digit * digit,
                             a + ca * digit, b + cb * digit, word + (digit,))

    return visit(0, CAP, 0, 0, ())


def orbit(word):
    out = set()
    for _ in range(2 * DEGREE):
        out.add(word)
        word = (-word[-1],) + word[:-1]
    return out


def main():
    left = defaultdict(list)
    left_count = 0
    for syndrome, energy, word in half_words(range(8)):
        left[syndrome].append((energy, word))
        left_count += 1
    physical = set()
    for (a, b), energy, word in half_words(range(8, DEGREE)):
        for other_energy, other in left.get((-a % P, -b % P), ()):
            if other_energy + energy <= CAP:
                physical.add(other + word)
    conjugate = F[:1] + tuple(-u for u in F[:0:-1])
    assert physical == orbit(F) | orbit(conjugate) | {(0,) * DEGREE}
    counts = Counter(sum(x * x for x in v) for v in physical)
    assert counts == {0: 1, 14: 64}
    print(f"{left_count} half-vectors per half, {len(left)} left syndromes, "
          f"complete grade counts {dict(sorted(counts.items()))}")


if __name__ == "__main__":
    main()
