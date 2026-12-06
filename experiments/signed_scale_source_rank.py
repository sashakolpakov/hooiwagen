"""Exact modular source test for signed scale identities on a native ball.

Run with python3 experiments/signed_scale_source_rank.py. The optional
--score-radius W checks the pair test on every isolating maximum score with
integer weights in [-W,W]^4. A modular obstruction rules out an integer
identity. Passing the modular test alone does not certify such an identity.
"""

import argparse
from collections import Counter
from itertools import combinations, product
from math import isqrt


N, P, ROOT = 4, 17, 2


def energy(x):
    return sum(a * a for a in x)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def syndrome(x):
    return sum(a * pow(ROOT, i, P) for i, a in enumerate(x)) % P


def row_basis(rows, prime):
    basis = {}
    for row in rows:
        v = [x % prime for x in row]
        for j, x in enumerate(v):
            if x == 0:
                continue
            if j not in basis:
                inv = pow(x, -1, prime)
                basis[j] = [a * inv % prime for a in v]
                break
            for i in range(j, len(v)):
                v[i] = (v[i] - x * basis[j][i]) % prime
    return list(basis.values())


def native_ball():
    # X - ROOT supplies the incumbent directly from the input.
    cap = 1 + ROOT * ROOT
    digits = range(-isqrt(cap), isqrt(cap) + 1)
    words = [x for x in product(digits, repeat=N) if 0 < energy(x) <= cap]
    minimum = min(energy(x) for x in words if syndrome(x) == 0)
    ball = [x for x in words if energy(x) <= minimum]
    return minimum, ball, [x for x in ball if syndrome(x) == 0]


def winning_slice(ball, minima, weights):
    score = max(dot(weights, x) for x in minima)
    winners = [x for x in minima if dot(weights, x) == score]
    words = tuple(x for x in ball if dot(weights, x) == score)
    return score, winners, words


def modular_rows(words):
    rows = [[0] * (N + 1) for _ in range(P)]
    for x in words:
        row = rows[syndrome(x)]
        for j, value in enumerate((1,) + x):
            row[j] += value
    return rows


def scale_tests(words, prime, arity, stop_on_source=False):
    hist = modular_rows(words)
    physical = row_basis(((1,) + x for x in words), prime)
    source_tests = [row * arity for row in physical]
    results = Counter()
    # Normalize one multiplier to 1. Repeated multipliers combine their masks.
    choices = (((k,) for k in range(1, P)) if arity == 2
               else combinations(range(2, P), arity - 1))
    for rest in choices:
        scales = (1,) + rest
        rows = [[a for k in scales for a in hist[t * k % P]]
                for t in range(1, P)]
        basis = row_basis(rows, prime)
        # A kernel vector has nontrivial summed mask on the physical span iff
        # at least one diagonal source-test row is outside this row space.
        gain = len(row_basis(basis + source_tests, prime)) - len(basis)
        results[len(basis), gain] += 1
        if stop_on_source and gain:
            break
    return results


def score_sweep(ball, minima, radius):
    slices = Counter()
    for w in product(range(-radius, radius + 1), repeat=N):
        score, winners, words = winning_slice(ball, minima, w)
        if score and len(winners) == 1:
            slices[words] += 1
    for prime in (2, P):
        possible = 0
        for words, count in slices.items():
            tests = scale_tests(words, prime, 2, stop_on_source=True)
            if any(gain for _, gain in tests):
                possible += count
        print(f"score radius {radius}, F_{prime}: {possible}/{slices.total()} "
              f"isolating weights permit a modular pair source "
              f"({len(slices)} distinct winning slices tested)")


def other_score_identity(ball, minima):
    # A different winning score has a genuine signed identity over F_2.
    score, winners, words = winning_slice(ball, minima, (-1, 0, 0, 0))
    assert (score, winners, len(words)) == (2, [(-2, 1, 0, 0)], 7)
    left, right = Counter(), Counter()
    for x in words:
        signed = dot((1, 2, 4, 8), x)
        if signed % P:
            left[signed] += x[1] % 2
            right[2 * signed] += (1 + sum(x[1:])) % 2
    assert {t for t, c in left.items() if c % 2} == {-4}
    assert {t for t, c in right.items() if c % 2} == {-4}
    # The summed mask 1+x2+x3 takes both values on the ordinary slice.
    assert {(1 + x[2] + x[3]) % 2 for x in words} == {0, 1}
    print("Alternative score -x0=2: exact F_2 signed identity at scales 1,2 "
          "with nontrivial summed mask 1+x2+x3")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score-radius", type=int)
    options = parser.parse_args()
    if options.score_radius is not None and options.score_radius < 0:
        parser.error("--score-radius must be nonnegative")
    assert pow(ROOT, N, P) == P - 1
    minimum, ball, minima = native_ball()
    score, winners, words = winning_slice(ball, minima, (-1, -1, 0, 0))
    assert (minimum, score, winners, len(words)) == (5, 2, [(0, -2, 1, 0)], 19)
    print(f"n={N}, p={P}, root={ROOT}, minimum={minimum}, score={score}, "
          f"ball slice={len(words)}, unique native word={winners[0]}")
    for prime in (2, P):
        pairs = scale_tests(words, prime, 2)
        assert pairs == {(4, 0): 1, (8, 0): 15}
        unequal_triples = scale_tests(words, prime, 3)
        assert sum(count for (_, gain), count in unequal_triples.items() if gain) == (
            6 if prime == 2 else 0)
        assert unequal_triples.total() == 105
        print(f"F_{prime}: no new source for all 16 pair ratios; "
              f"{6 if prime == 2 else 0}/105 distinct triples permit a modular source")
    other_score_identity(ball, minima)
    if options.score_radius is not None:
        score_sweep(ball, minima, options.score_radius)
    print("PASS")


if __name__ == "__main__":
    main()
