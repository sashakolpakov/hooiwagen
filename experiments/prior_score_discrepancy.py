"""Exact cross-score cancellation on a native degree-eight shell.

Production uses evaluations of a Laurent polynomial, one energy/score/
small-residue transfer and linear algebra. The last function independently
enumerates the physical shell after the search has finished.
"""

from collections import Counter
from math import isqrt
from random import Random

import numpy as np


N, P, OMEGA, ENERGY = 8, 337, 191, 6
MODULUS, FIELD = 29, 65537
ROW = tuple((pow(OMEGA, i, P) + P // 2) % P - P // 2 for i in range(N))
RNG = Random(4)
WEIGHTS = tuple(RNG.randint(-4, 4) for _ in range(N))
BOUND = ENERGY * max(map(abs, ROW))


def evaluations():
    # For fixed R = V mod M, all exponents (V-R)/M lie in this interval.
    lo = -((BOUND + MODULUS - 1) // MODULUS)
    hi = BOUND // MODULUS
    points = tuple(range(1, hi - lo + 2))
    assert len(points) > hi - lo and points[-1] < FIELD
    powers = {}

    def power(e):
        if e not in powers:
            powers[e] = np.array([pow(x, e, FIELD) for x in points], dtype=np.int64)
        return powers[e]

    shape = (N + 1, len(points))
    one = np.zeros(shape, dtype=np.int64)
    one[0] = 1
    layer = {(0, 0, 0): one}
    transitions = 0
    for i, (a, w) in enumerate(zip(ROW, WEIGHTS)):
        next_layer = {}
        for (spent, score, residue), values in layer.items():
            cap = isqrt(ENERGY - spent)
            for x in range(-cap, cap + 1):
                carry, new_residue = divmod(residue + a * x, MODULUS)
                key = (spent + x * x, score + w * x, new_residue)
                out = next_layer.get(key)
                if out is None:
                    out = next_layer[key] = np.zeros(shape, dtype=np.int64)
                multiplier = power(carry)
                out[: i + 1] += multiplier * values[: i + 1]
                out[i + 1] += x * multiplier * values[0]
                transitions += 1
        for out in next_layer.values():
            out %= FIELD
        layer = next_layer
    shell = {(s, r): v for (q, s, r), v in layer.items() if q == ENERGY}
    return shell, power, len(points), transitions


def reduce_row(row, basis):
    result = row.copy()
    for i in sorted(basis):
        if result[i]:
            result = (result - result[i] * basis[i]) % FIELD
    return result


def insert(row, basis):
    rem = reduce_row(row, basis)
    pivots = np.flatnonzero(rem)
    if pivots.size:
        i = int(pivots[0])
        basis[i] = rem * pow(int(rem[i]), -1, FIELD) % FIELD


def read(values, target, basis):
    unit = reduce_row(target, basis)
    pivots = np.flatnonzero(unit)
    if not pivots.size:
        return None
    i = int(pivots[0])
    inverse = pow(int(unit[i]), -1, FIELD)
    readings = []
    for row in values:
        rem = reduce_row(row, basis)
        coeff = inverse * int(rem[i]) % FIELD
        if np.any((rem - coeff * unit) % FIELD):
            return None
        readings.append((coeff + FIELD // 2) % FIELD - FIELD // 2)
    return readings


def search():
    shell, power, size, transitions = evaluations()
    scores = sorted({s for s, _ in shell})
    hits = []
    tested = 0
    for j in range(-(BOUND // P), BOUND // P + 1):
        target = j * P
        exponent, residue = divmod(target, MODULUS)
        delta = power(exponent)
        basis = {}
        for index, score in enumerate(scores):
            values = shell.get((score, residue))
            if values is None:
                continue
            tested += 1
            readings = read(values, delta, basis)
            if readings and readings[0] == 1:
                x = tuple(readings[1:])
                if (sum(y * y for y in x) == ENERGY
                        and sum(w * y for w, y in zip(WEIGHTS, x)) == score
                        and sum(a * y for a, y in zip(ROW, x)) == target):
                    hits.append((score, target, x, len(basis), (N + 1) * index,
                                 int(values[0, 0]), read(values, delta, {}) is not None))
            for row in values:
                insert(row, basis)
    print(f"n={N}, p={P}, omega={OMEGA}, cap={ENERGY}, weights={WEIGHTS}")
    print(f"{size} evaluation points, {transitions} digit transitions, "
          f"{len(scores)} occupied ambient scores, {tested} nonempty score/carry tests")
    if not hits:
        raise AssertionError("no physically verified word")
    result = min(hits)
    print("first verified score, carry, word, earlier rank, possible earlier columns, "
          "raw records, baseline K=0:", result)
    return result


def audit(first):
    counts = Counter()
    native = []
    score, target, *_ = first

    def visit(x, spent, v, s):
        if len(x) == N:
            if spent and v % P == 0:
                native.append((spent, s, x))
            if spent == ENERGY and s == score and (v - target) % MODULUS == 0:
                counts[v - target] += 1
            return
        i = len(x)
        cap = isqrt(ENERGY - spent)
        for y in range(-cap, cap + 1):
            visit(x + (y,), spent + y*y, v + ROW[i]*y, s + WEIGHTS[i]*y)

    visit((), 0, 0, 0)
    mu = min(q for q, _, _ in native)
    minima = [(s, x) for q, s, x in native if q == mu]
    assert mu == ENERGY
    assert sorted(x for s, x in minima if s == min(t for t, _ in minima)) == [first[2]]
    assert min(s for s, _ in minima) == score
    assert len(counts) == 3 and all(v == 1 for v in counts.values())
    assert not first[-1]
    print(f"independent minimum {mu}, {len(minima)} minima; "
          f"winning slice raw discrepancy counts {dict(sorted(counts.items()))}")


if __name__ == "__main__":
    audit(search())
