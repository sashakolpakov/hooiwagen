"""Run from this directory with python3 -B test_arbitrary.py (Python + SymPy).

The reference enumerates physical open-plateau midpoints and takes differences
of their actual decoded integer states. The large-bit control has a separately
proved full-period hull. No explicit-state enumeration is used by the solver.
"""

from fractions import Fraction as F
from itertools import product
from math import ceil, floor
from random import Random

from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form

from arbitrary import arbitrary_hull


def direct_plateaus(columns, slopes, left, right):
    endpoints = {left, right}
    for slope in slopes:
        if slope == 0:
            continue
        speed = abs(slope)
        for whole in range(floor(speed * left) - 1, ceil(speed * right) + 1):
            time = (F(whole) + F(1, 2)) / speed
            if left < time < right:
                endpoints.add(time)
    endpoints = sorted(endpoints)
    states = []
    for lo, hi in zip(endpoints, endpoints[1:]):
        time = (lo + hi) / 2
        word = [floor(time * v + F(1, 2)) for v in slopes]
        states.append(tuple(sum(x * col[j] for x, col in zip(word, columns))
                            for j in range(len(columns[0]))))
    differences = [tuple(x - y for x, y in zip(state, states[0]))
                   for state in states[1:]]
    matrix = Matrix(differences).T if differences else Matrix.zeros(len(states[0]), 0)
    hnf = hermite_normal_form(matrix)
    return states[0], tuple(tuple(map(int, hnf.col(j))) for j in range(hnf.cols))


def compare(columns, slopes, left, right):
    answer = arbitrary_hull(columns, slopes, left, right)
    reference = direct_plateaus(columns, slopes, left, right)
    assert (answer.representative, answer.basis) == reference, (columns, slopes, left, right, answer, reference)
    # Every claimed fast witness is an actual threshold with no active slower
    # participant (skip groups whose simultaneous signed image cancels).
    for f, numerator in answer.private_witnesses:
        time = F(numerator, 2 * f)
        assert left < time < right and numerator % 2 == 1
        slow = {}
        for slope, col in zip(slopes, columns):
            if 0 < abs(slope) < f and (slope * time).denominator == 2:
                target = slow.setdefault(abs(slope), [0] * len(col))
                for j, val in enumerate(col):
                    target[j] += val if slope > 0 else -val
        assert all(not any(col) for col in slow.values())
    return answer


def test_exhaustive():
    columns = ((2, 0), (1, 3), (0, 6))
    intervals = [(F(-5, 4), F(-1, 4)), (F(-1, 2), F(0)), (F(-1, 6), F(1, 6)),
                 (F(0), F(1)), (F(1, 6), F(1, 2)), (F(1, 2), F(13, 6))]
    count = tails = 0
    stages = {"private_only": 0, "tail_only": 0, "private_and_tail": 0, "constant": 0}
    for slopes in product(range(-3, 4), repeat=3):
        for left, right in intervals:
            answer = compare(columns, slopes, left, right)
            count += 1
            has_private = bool(answer.private_witnesses)
            has_tail = answer.tail_frequency is not None
            key = (("constant", "tail_only"), ("private_only", "private_and_tail"))[has_private][has_tail]
            stages[key] += 1
            tails += answer.tail_thresholds
    print("Exhaustive signed slopes [-3,3]^3 x 6 intervals:", count, "exact matches")
    print("Branches:", stages, "| total distinct enumerated tail thresholds:", tails)


def test_seeded_matrices():
    rng = Random(713)
    for _ in range(96):
        width = rng.randrange(1, 8)
        dim = rng.randrange(1, 5)
        cols = tuple(tuple(rng.randrange(-4, 5) for _ in range(dim)) for _ in range(width))
        slopes = tuple(rng.randrange(-12, 13) for _ in range(width))
        left = F(rng.randrange(-19, 20), rng.randrange(1, 13))
        right = left + F(rng.randrange(1, 13), rng.randrange(1, 17))
        compare(cols, slopes, left, right)
    print("Fixed-seed rectangular matrices:", 96, "exact matches")


def test_controls():
    single = compare(((4,), (8,), (6,), (10,)), (105, 35, 21, 15), F(2, 210), F(4, 210))
    assert single.representative == (4,) and single.basis == ((12,),)
    assert single.tail_incidences == 2 and single.tail_thresholds == 1
    print("Simultaneous unsaturated tail:", single.representative, "+ span", single.basis,
          "| incidences", single.tail_incidences, "thresholds", single.tail_thresholds)

    full = compare(((6, 0), (0, 10)), (5, 3), F(0), F(1))
    assert full.basis == ((6, 0), (0, 10))
    print("Full-rank unsaturated hull: index", 60)

    constant = compare(((1, 2), (1, 2), (3, -2)), (5, -5, 0), F(-1, 10), F(37, 10))
    assert constant.representative == (0, 0) and constant.basis == ()
    print("Mixed-sign cancellation and a zero velocity: singleton", constant.representative)

    start = F(1, 2)
    endpoint = compare(((1, 0), (0, 1)), (-1, 1), start, F(3, 2))
    assert endpoint.representative == (-1, 1) and endpoint.basis == ()
    print("Opposite signed endpoint ties: singleton", endpoint.representative)

    # Each frequency has a private odd numerator on any interval of length
    # greater than one. Hence the group sums below generate the entire hull.
    # Starting just after numerator 2 makes the fastest trial reject 3,5,7,9.
    scale = (1 << 240) + 1
    shift = -(1 << 200)
    left = F(shift) + F(2, 210 * scale)
    cols = ((6, 0), (0, 10), (12, 0), (0, 20), (0, 30))
    slopes = tuple(scale * f for f in (105, 35, 21, 15, -15))
    large = arbitrary_hull(cols, slopes, left, left + 2)
    assert large.basis == ((6, 0), (0, 10))
    assert large.representative == (scale * shift * (6 * 105 + 12 * 21) + 6,
                                    scale * shift * (10 * 35 + 20 * 15 - 30 * 15))
    assert len(large.private_witnesses) == 4 and large.tail_thresholds == 0
    assert large.private_witnesses[0] == (105 * scale, 210 * scale * shift + 11)
    print("Large integer slopes:", max(abs(v).bit_length() for v in slopes),
          "bits | anchor coordinate bits", max(abs(v).bit_length() for v in large.representative),
          "| tested odd numerators", large.candidates_tested,
          "| private witnesses", len(large.private_witnesses), "| tail", large.tail_thresholds,
          "| index", 60)


if __name__ == "__main__":
    test_exhaustive()
    test_seeded_matrices()
    test_controls()
