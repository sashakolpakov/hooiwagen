#!/usr/bin/env python3
"""Coefficient-span chart candidates. Spurious words are permitted.

No parameter enumeration occurs in candidate_basis. Exhaustive finite-field
enumeration below is an independent replay only. A verified integer word is
a witness; NO means no covered chart word, not unrestricted lattice NO.
"""
from itertools import product
import json


class Ring:
    def __init__(self, prime, variables):
        self.p, self.n = prime, variables
        self.one = {(0,) * variables: 1}

    def clean(self, polynomial):
        return {e: c % self.p for e, c in polynomial.items() if c % self.p}

    def scale(self, polynomial, coefficient):
        return self.clean({e: c * coefficient for e, c in polynomial.items()})

    def add(self, a, b):
        out = dict(a)
        for exponent, coefficient in b.items():
            out[exponent] = out.get(exponent, 0) + coefficient
        return self.clean(out)

    def mul(self, a, b):
        out = {}
        for e, c in a.items():
            for f, d in b.items():
                exponent = tuple(x + y for x, y in zip(e, f))
                out[exponent] = out.get(exponent, 0) + c * d
        return self.clean(out)


def candidate_basis(ring, images, alphabets):
    if len(images) != len(alphabets):
        raise ValueError("incompatible chart dimensions")
    images = [(ring.clean(a), ring.clean(b)) for a, b in images]
    if any(not denominator for _, denominator in images):
        return []
    records = [(ring.one, ())]
    for (numerator, denominator), alphabet in zip(images, alphabets):
        if len({value % ring.p for value in alphabet}) != len(alphabet):
            raise ValueError("labels must be distinct in the prime field")
        factors = []
        for target in alphabet:
            indicator = ring.one
            for other in alphabet:
                if other != target:
                    indicator = ring.mul(indicator, ring.add(
                        numerator, ring.scale(denominator, -other)))
            factors.append((target, indicator))
        pivots, selected = {}, []
        for polynomial, prefix in records:
            for target, factor in factors:
                original = ring.mul(polynomial, factor)
                row = dict(original)
                while row:
                    pivot = max(row, key=lambda e: (sum(e), e))
                    if pivot not in pivots:
                        pivots[pivot] = ring.scale(row, pow(row[pivot], -1, ring.p))
                        # Keep ORIGINAL indicator, not its row-reduced vector.
                        selected.append((original, prefix + (target,)))
                        break
                    row = ring.add(row, ring.scale(pivots[pivot], -row[pivot]))
        records = selected
    assert len({word for _, word in records}) == len(records)
    return records


def decide(records, predicate):
    for _, word in records:
        if predicate(word):
            return "WITNESS", word
    return "NO_CHART_WITNESS", None


def f4mul(a, b):
    result = 0
    while b:
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
        if a & 4:
            a ^= 7  # X²+X+1
    return result


def brute_images(ring, images, alphabets, extension=False):
    """Small reference enumeration, never called by the candidate algorithm."""
    size = 4 if extension else ring.p
    mul = f4mul if extension else lambda a, b: a * b % ring.p
    add = (lambda a, b: a ^ b) if extension else lambda a, b: (a + b) % ring.p
    def evaluate(polynomial, point):
        out = 0
        for exponent, coefficient in polynomial.items():
            value = coefficient
            for x, power in zip(point, exponent):
                for _ in range(power):
                    value = mul(value, x)
            out = add(out, value)
        return out
    words = set()
    for point in product(range(size), repeat=ring.n):
        word = []
        for (numerator, denominator), alphabet in zip(images, alphabets):
            n, d = evaluate(numerator, point), evaluate(denominator, point)
            matches = [label for label in alphabet
                       if d and mul(label % ring.p, d) == n]
            if not matches:
                break
            word.append(matches[0])
        else:
            words.add(tuple(word))
    return words


def replay():
    r = Ring(3, 2)
    x, y = {(1, 0): 1}, {(0, 1): 1}
    guard = r.add(r.one, r.mul(x, x))
    images = [(x, r.one), (y, r.one), (r.mul(r.add(x, y), guard), guard)]
    alphabets = [(0, 1)] * 3
    records = candidate_basis(r, images, alphabets)
    candidates = {word for _, word in records}
    actual = brute_images(r, images, alphabets)
    assert actual <= candidates
    spurious = candidates - actual
    assert spurious  # X,Y forced into F3, so this is spurious over Fbar too.
    ghost = next(iter(spurious))
    assert decide(records, lambda word: word == ghost) == ("WITNESS", ghost)
    missing = next(word for word in product((0, 1), repeat=3) if word not in candidates)
    assert missing not in actual
    assert decide(records, lambda word: word == missing) == ("NO_CHART_WITNESS", None)
    binary = Ring(2, 2)
    images4 = [(binary.add(x, binary.mul(x, x)), binary.one),
               (y, binary.one), (binary.mul(x, y), binary.one)]
    retained4 = {word for _, word in candidate_basis(binary, images4, alphabets)}
    base, extension = (brute_images(binary, images4, alphabets, flag)
                       for flag in (False, True))
    assert extension <= retained4 and (1, 0, 0) in extension - base
    native = Ring(7, 2)
    px, py = {(1, 0): 1}, {(0, 1): 1}
    c = lambda value: native.scale(native.one, value)
    chart = [(native.add(px, c(-1)), native.one),
             (native.add(py, c(-1)), native.one), (c(-1), native.one),
             (native.add(c(2), native.scale(native.add(px, py), -1)), native.one)]
    labels = [(-1, 0), (-1, 0), (-1,), (0, 1, 2)]
    words = {word for _, word in candidate_basis(native, chart, labels)}
    valid = lambda word: any(word) and sum(a * b for a, b in zip((1, 3, 9, 27), word)) % 41 == 0
    witness = next(word for word in words if valid(word))
    assert sum(value * value for value in witness) == 7
    assert decide(candidate_basis(native, chart, labels),
                  lambda word: valid(word) and sum(x * x for x in word) <= 6)[0] == "NO_CHART_WITNESS"
    assert not any(any(word) and sum(v * v for v in word) < 7 and valid(word)
                   for word in product(range(-2, 3), repeat=4))
    assert not candidate_basis(r, [(x, {})], [(0, 1)])
    assert not candidate_basis(r, [(x, {(0, 0): 3})], [(0, 1)])
    assert [word for _, word in candidate_basis(r, [({}, r.one)], [(0, 1)])] == [(0,)]
    print(json.dumps({"status": "PASS", "bivariate_actual_words": len(actual),
                      "bivariate_candidates": len(candidates), "spurious": len(spurious),
                      "F4_only_word_retained": [1, 0, 0], "native_prime": 41,
                      "native_witness": witness, "native_minimum": 7,
                      "NO_scope": "no covered chart witness"}, indent=2))


if __name__ == "__main__":
    replay()
