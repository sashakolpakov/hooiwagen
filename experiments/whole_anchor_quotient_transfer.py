"""Replay quotient cuts across all anchor keys in a physical graph."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, lcm

from balanced_overshoot_probe import integer_ball, length

N = 8
PRIME = 3217
ROOT = 279
CAP = 11
MOVES = (
    (1, -1, -2, -1, 1, 0, 0, 2),
    (0, 0, 2, -1, 1, 2, 1, -1),
)
WINDOWS = ((1, 981), (2, 953), (3, 959), (3, 968), (3, 993), (9, 705), (9, 765))


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def add_row(pivots, row):
    for i in range(len(row)):
        value = row[i]
        if not value:
            continue
        if i not in pivots:
            pivots[i] = row
            return True
        pivot = pivots[i]
        row = [a * pivot[i] - b * value for a, b in zip(row, pivot)]
        content = gcd(*row)
        if content > 1:
            row = [a // content for a in row]
    return False


class WitnessSpan:
    def __init__(self):
        self.pivots = {}
        self.witnesses = []

    def add(self, witness):
        if add_row(self.pivots, [1, *witness]):
            self.witnesses.append(witness)

    def relation(self):
        free = set(range(N + 1)) - self.pivots.keys()
        assert len(free) == 1
        row = [Fraction(0)] * (N + 1)
        row[free.pop()] = Fraction(1)
        for i, pivot in sorted(self.pivots.items(), reverse=True):
            row[i] = -dot(pivot[i + 1 :], row[i + 1 :]) / pivot[i]
        denominator = lcm(*(a.denominator for a in row))
        relation = tuple(int(a * denominator) for a in row)
        assert all(dot(relation, (1, *witness)) == 0 for witness in self.witnesses)
        return relation


def empty_state():
    return [0, WitnessSpan()]


def build_graph(weights, modulus):
    origin = WitnessSpan()
    origin.add(())
    states = {(0, 0, 0, 0, 0): [1, origin]}
    for i in range(N):
        extended = defaultdict(empty_state)
        digits = range(1, 3) if i == 0 else range(-2, 3)
        for (left, right, residue, t0, t1), (count, basis) in states.items():
            for d in digits:
                a = left + (d * d if i < N // 2 else 0)
                b = right + (d * d if i >= N // 2 else 0)
                if a > 6 or b > 6 or a + b > CAP or (i == N // 2 - 1 and a < 5):
                    continue
                key = (
                    a,
                    b,
                    (residue + weights[i] * d) % modulus,
                    t0 + MOVES[0][i] * d,
                    t1 + MOVES[1][i] * d,
                )
                record = extended[key]
                record[0] += count
                for witness in basis.witnesses:
                    record[1].add((*witness, d))
        states = extended
    return states


def price_window(multiplier, modulus, small_moves):
    weights = tuple(
        (multiplier * pow(ROOT, i, PRIME) + PRIME // 2) % PRIME - PRIME // 2
        for i in range(N)
    )
    bound = max(map(abs, weights)) * min(CAP, isqrt(N * CAP)) // PRIME
    allowed = {h * PRIME % modulus for h in range(-bound, bound + 1)}
    terminal = build_graph(weights, modulus)
    counts = [0, 0, 0, 0]
    spans = [WitnessSpan(), WitnessSpan(), WitnessSpan()]
    for (left, right, residue, t0, t1), (count, basis) in terminal.items():
        if left + right != CAP:
            continue
        counts[0] += count
        if residue not in allowed:
            continue
        tests = (
            True,
            2 * max(abs(t0), abs(t1)) <= 12,
            all(2 * (a * t0 + b * t1) <= cost for a, b, cost in small_moves),
        )
        for i, passed in enumerate(tests):
            if passed:
                counts[i + 1] += count
                for witness in basis.witnesses:
                    spans[i].add(witness)
    ranks = [len(span.pivots) for span in spans]
    return counts, ranks, spans[-1].relation()


def affine_line_words(relations):
    pivots = {}
    for constant, *coefficients in relations:
        add_row(pivots, [*coefficients, constant])
    free = set(range(N)) - pivots.keys()
    assert len(free) == 1 and len(pivots) == N - 1 and N not in pivots
    free_index = free.pop()
    for digit in range(-isqrt(CAP), isqrt(CAP) + 1):
        word = [Fraction(0)] * N
        word[free_index] = Fraction(digit)
        for i, row in sorted(pivots.items(), reverse=True):
            word[i] = -(row[-1] + dot(row[i + 1 : -1], word[i + 1 :])) / row[i]
        if all(value.denominator == 1 for value in word):
            yield tuple(map(int, word))


def in_family(word):
    return word[0] > 0 and length(word) == CAP and length(word[: N // 2]) in (5, 6)


def replay():
    weights = tuple(pow(ROOT, i, PRIME) for i in range(N))
    assert all(dot(weights, move) % PRIME == 0 and length(move) == 12 for move in MOVES)
    assert dot(*MOVES) == -4
    # The Gram eigenvalues are 8 and 16. Every vector through 4*CAP
    # therefore has both multiplier magnitudes at most two.
    small_moves = [
        (a, b, 12 * (a * a + b * b) - 8 * a * b)
        for a, b in product(range(-2, 3), repeat=2)
        if 12 * (a * a + b * b) - 8 * a * b <= 4 * CAP
    ]
    assert min(cost for _, _, cost in small_moves if cost) == 12

    relations = []
    for multiplier, modulus in WINDOWS:
        counts, ranks, relation = price_window(multiplier, modulus, small_moves)
        if (multiplier, modulus) == WINDOWS[0]:
            assert counts == [2880, 15, 9, 8] and ranks == [9, 9, 8]
            assert relation == (381, -250, -161, -177, -4, 164, 75, -181, 56)
        relations.append(relation)
        print(
            f"multiplier={multiplier} modulus={modulus} counts={counts} ranks={ranks}"
        )

    proposed = {
        word
        for word in affine_line_words(relations)
        if in_family(word) and dot(weights, word) % PRIME == 0
    }
    native = [
        word
        for word, grade in integer_ball(N, CAP)
        if grade and dot(weights, word) % PRIME == 0
    ]
    assert min(map(length, native)) == CAP
    direct = {word for word in native if in_family(word)}
    assert proposed == direct and len(direct) == 2
    assert all(
        dot(relation, (1, *word)) == 0 for word in direct for relation in relations
    )
    print(f"independent affine equations={len(relations)}, exact lifts={len(proposed)}")


if __name__ == "__main__":
    replay()
