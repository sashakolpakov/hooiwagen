"""Check a necessary condition for two modular updates on the degree-64 fixture.

Requires NumPy. A checked partition makes the finite exclusion exhaustive.
"""
from itertools import combinations
from math import comb
import random

import numpy as np

from native_cofactor import DEGREE, PRIME, REPRESENTATIVE, ROOT, evaluate


def feature_values():
    powers = [pow(ROOT, i, PRIME) for i in range(DEGREE)]
    roots = [pow(ROOT, 2 * j + 1, PRIME) for j in range(1, DEGREE)]
    values = []
    for digit in range(1, 9):
        coeff = [((2**digit * x) // PRIME) % 2 for x in powers]
        row = [evaluate(coeff, rho, PRIME) for rho in roots]
        offset = next(a for a in range(DEGREE + 1)
                      if all((v + a) % PRIME for v in row))
        values.append([(v + offset) % PRIME for v in row])
    roots = np.array(roots, dtype=np.int64)
    base = np.array([evaluate(REPRESENTATIVE, int(rho), PRIME) for rho in roots],
                    dtype=np.int64)
    rotations = []
    for _ in range(DEGREE):
        rotations.append(base)
        base = base * roots % PRIME
    return np.array(values, dtype=np.int64), np.array(rotations)


def fitting_blocks(features, rng, inverses):
    """Find five blocks where every quadruple determines a unique affine fit."""
    for attempt in range(1, 1001):
        order = list(range(DEGREE - 1))
        rng.shuffle(order)
        blocks = [order[i::5] for i in range(5)]
        quadruples = np.array([q for block in blocks
                               for q in combinations(block, 4)], dtype=int)
        assert sorted(map(len, blocks)) == [12, 12, 13, 13, 13]
        anchor = quadruples[:, 0]
        # The rows of each source matrix are the three feature differences.
        difference = features[quadruples[:, 1:]] - features[anchor, None, :]
        first, second, third = difference.transpose(1, 0, 2)
        cofactors = np.stack((np.cross(second, third), np.cross(third, first),
                              np.cross(first, second)), axis=1) % PRIME
        det = (first * cofactors[:, 0, :]).sum(axis=1) % PRIME
        if np.all(det):
            inverse_rows = inverses[det, None, None] * cofactors % PRIME
            return attempt, quadruples, inverse_rows
    raise RuntimeError("No full-spark partition found in the stated attempt budget")


def test_triple(features, rotations, rng, inverses):
    attempts, quadruples, inverse_rows = fitting_blocks(features, rng, inverses)
    a, b, c, d = quadruples.T
    maximum_over_fits = 0
    winner = None
    for shift, output in enumerate(rotations):
        differences = (np.stack((output[b], output[c], output[d]), axis=1)
                       - output[a, None])
        slopes = (inverse_rows * differences[:, :, None]).sum(axis=1) % PRIME
        constants = (output[a] - (slopes * features[a]).sum(axis=1)) % PRIME
        predicted = (slopes @ features.T + constants[:, None]) % PRIME
        matches = predicted == output
        assert np.all(matches[np.arange(len(a))[:, None], quadruples])
        scores = matches.sum(axis=1)
        i = int(np.argmax(scores))
        if int(scores[i]) > maximum_over_fits:
            maximum_over_fits = int(scores[i])
            winner = (shift, [int(constants[i]), *map(int, slopes[i])],
                      (np.flatnonzero(matches[i]) + 1).tolist())
    return attempts, len(quadruples), maximum_over_fits, winner


def main():
    assert (DEGREE, PRIME, ROOT) == (64, 67073, 1266)
    values, rotations = feature_values()
    inverses = np.array([pow(i, PRIME - 2, PRIME) for i in range(PRIME)],
                        dtype=np.int64)
    scores = {}
    winner = None
    maximum = 0
    trials = 0
    total_quadruples = 0
    for triple in combinations(range(8), 3):
        seed = 4096 + sum((index + 1) << (4 * j) for j, index in enumerate(triple))
        result = test_triple(values[list(triple)].T, rotations,
                             random.Random(seed), inverses)
        attempts, count, best, record = result
        assert count == 2 * comb(12, 4) + 3 * comb(13, 4)
        trials += attempts
        total_quadruples += count * len(rotations)
        scores[best] = scores.get(best, 0) + 1
        if best > maximum:
            maximum = best
            winner = (tuple(i + 1 for i in triple), record)
    # A form with >=16 matches must have >=4 in one of five blocks.
    # Those four features affinely span 3-space, so they give its exact fit.
    # Sign-negating a minimum just negates all form coefficients.
    print("triple histogram of maxima over enumerated fits", scores)
    print("partition attempts", trials, "quadruple-rotation fits", total_quadruples)
    print("largest enumerated fit", maximum, winner)
    assert maximum < 16
    print("PASS: two updates with at most two parents each miss the minimum for this digit pool")


if __name__ == "__main__":
    main()
