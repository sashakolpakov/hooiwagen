"""Exact finite-index midpoint search. Run with python3 experiments/midpoint_facets.py."""

from collections import defaultdict
from fractions import Fraction
from heapq import heappop, heappush
from itertools import combinations, product
from math import isqrt, prod
from random import Random

from pairing_search import difference, energy, inverse


def add(left, right):
    return tuple(x + y for x, y in zip(left, right))


def label(word, checks):
    return tuple(sum(x * y for x, y in zip(word, row)) % modulus
                 for row, modulus in checks)


def midpoint_search(gram, facets, checks, *, incumbent=None, target=None, cap=None):
    """Optimize in the kernel, or return a target witness, a short kernel word, or empty.

    facets contains the complete signed list for the ambient lattice.  In
    decision mode target is nonzero. A kernel answer leaves its coset undecided.
    """
    dim = len(gram)
    zero = (0,) * dim
    kernel = label(zero, checks)
    optimize = target is None
    if optimize:
        assert any(incumbent) and label(incumbent, checks) == kernel
        bound, target = energy(gram, incumbent), kernel
    else:
        assert target != kernel and cap >= 0
        bound = cap

    heap, seen = [(0, zero)], {zero}
    buckets = defaultdict(list)
    steps = [(r, label(r, checks)) for r in facets]
    popped = max_bucket = 0

    while heap and 2 * heap[0][0] <= bound:
        _, u = heappop(heap)
        popped += 1
        tag = label(u, checks)
        bucket = buckets[tag]
        bucket.append(u)
        max_bucket = max(max_bucket, len(bucket))
        if not optimize and len(bucket) == dim + 2:
            for first, second in combinations(bucket, 2):
                diff = difference(first, second)
                if energy(gram, diff) <= bound:
                    return "kernel", diff, popped, max_bucket
            raise AssertionError("strictly obtuse bucket exceeded dimension bound")
        if tag == target and any(u):
            if not optimize:
                return "target", u, popped, max_bucket
            incumbent, bound = u, energy(gram, u)

        for r, rtag in steps:
            # u is already in its bucket, so the two endpoints may coincide.
            complement = tuple((goal - left - middle) % modulus
                               for goal, left, middle, (_, modulus)
                               in zip(target, tag, rtag, checks))
            ur = add(u, r)
            for v in buckets.get(complement, ()):
                word = add(ur, v)
                if any(word):
                    value = energy(gram, word)
                    if value <= bound:
                        if not optimize:
                            return "target", word, popped, max_bucket
                        incumbent, bound = word, value
            if ur not in seen:
                seen.add(ur)
                heappush(heap, (energy(gram, ur), ur))
    if optimize:
        return "minimum", incumbent, popped, max_bucket
    return "empty", None, popped, max_bucket


def ball(gram, cap):
    dual = inverse(gram)
    widths = [isqrt(int(cap * dual[i][i])) for i in range(len(gram))]
    for word in product(*(range(-width, width + 1) for width in widths)):
        if energy(gram, word) <= cap:
            yield word


def signed_facets(gram):
    """Tiny independent reference constructor by unique shortest pairs modulo 2."""
    dim = len(gram)
    parities = list(product(range(2), repeat=dim))
    best = {bits: energy(gram, bits) for bits in parities if any(bits)}
    ties = defaultdict(list)
    for word in ball(gram, max(best.values())):
        bits = tuple(x % 2 for x in word)
        if not any(bits):
            continue
        value = energy(gram, word)
        if value < best[bits]:
            best[bits], ties[bits] = value, []
        if value == best[bits]:
            ties[bits].append(word)
    return [word for bits in best if len(ties[bits]) == 2 for word in ties[bits]]


def check(gram, checks, incumbent, reference_cap, sharp=False):
    facets = signed_facets(gram)
    words = list(ball(gram, reference_cap))
    kernel = label((0,) * len(gram), checks)
    expected = min(energy(gram, w) for w in words if any(w) and label(w, checks) == kernel)
    status, actual, popped, largest = midpoint_search(gram, facets, checks, incumbent=incumbent)
    assert status == "minimum" and label(actual, checks) == kernel and energy(gram, actual) == expected
    assert popped == sum(2 * energy(gram, w) <= expected for w in words)
    assert largest <= 2 * len(gram)
    if sharp:
        assert largest == 2 * len(gram)

    # Enumerating labels is only for this finite reference test.
    decision_checks = 0
    moduli = [modulus for _, modulus in checks]
    assert popped <= 2 * len(gram) * prod(moduli)
    for tag in product(*(range(modulus) for modulus in moduli)):
        if tag == kernel:
            continue
        for cap in (0, expected - Fraction(1, 2), reference_cap):
            status, result, _, _ = midpoint_search(gram, facets, checks, target=tag, cap=cap)
            if status == "empty":
                assert not any(label(w, checks) == tag and energy(gram, w) <= cap for w in words)
            else:
                assert any(result) and energy(gram, result) <= cap
                assert label(result, checks) == (kernel if status == "kernel" else tag)
                assert status in {"kernel", "target"}
            decision_checks += 1
    return decision_checks


def main():
    def identity(d):
        return [[int(i == j) for j in range(d)] for i in range(d)]

    cases = []
    for n, p, root, cap in [(2, 5, 2, 5), (4, 17, 2, 5), (4, 41, 3, 7), (4, 73, 10, 9)]:
        assert pow(root, n, p) == p - 1
        cases.append((identity(n), [([pow(root, j, p) for j in range(n)], p)],
                      (-root, 1) + (0,) * (n - 2), cap))
    cases.extend([
        ([[2, 1], [1, 2]], [([1, 2], 5)], (5, 0), 6),
        ([[3, 1], [1, 2]], [([1, 1], 4), ([1, -1], 6)], (12, 0), 27),
        ([[1, Fraction(1, 3)], [Fraction(1, 3), 2]], [([2, 1], 5)], (5, 0), 8),
        (identity(4), [([1] * 4, 2)], (2, 0, 0, 0), 2, True),
    ])
    rng = Random(20261202)
    for _ in range(12):
        t = [[rng.randrange(-2, 3) for _ in range(2)] for _ in range(2)]
        gram = [[int(i == j) + sum(row[i] * row[j] for row in t)
                 for i in range(2)] for j in range(2)]
        modulus = rng.randrange(2, 6)
        cases.append((gram, [([1, rng.randrange(modulus)], modulus)], (modulus, 0),
                      modulus**2 * gram[0][0]))
    decisions = sum(check(*case) for case in cases)
    print(f"PASS: {len(cases)} exact minima, {decisions} prescribed-syndrome decisions, sharp 2d bucket")


if __name__ == "__main__":
    main()
