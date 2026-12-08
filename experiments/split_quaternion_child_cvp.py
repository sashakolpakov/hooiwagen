"""Replay the principal-child CVP step on V(R). The track chart is supplied."""

from fractions import Fraction
from pathlib import Path
import sys

from sympy import eye

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "manuscript" / "dyadic-decoding"))
from ramified_decode import decode_ideal


def even_sum_distance(target):
    """Distance to D_N, using separability followed by one parity correction."""
    nearest = [round(t) for t in target]
    cost = sum((z - t) ** 2 for z, t in zip(nearest, target))
    if sum(nearest) % 2:
        cost += min(1 - 2 * abs(z - t) for z, t in zip(nearest, target))
    return cost


def check(degree, target):
    shift = (-eye(degree)[-1:, :]).col_join(eye(degree)[:-1, :])
    child = eye(degree) - shift
    candidates = []
    for half in (0, Fraction(1, 2)):
        for parity in (0, 1):
            offset = [half] * degree
            offset[0] += parity
            witness = []
            total = 0
            for start in (0, degree):
                subtarget = [target[start + i] - offset[i] for i in range(degree)]
                word, cost, widths = decode_ideal(child, subtarget)
                assert max(widths) == 1
                witness.extend(w + o for w, o in zip(word, offset))
                total += cost
            assert total == sum((z - t) ** 2 for z, t in zip(witness, target))
            candidates.append((total, witness))

    cost, word = min(candidates, key=lambda pair: pair[0])
    # The ambient lattice is D_{2n} plus its common half-integer translate.
    ambient = min(even_sum_distance([t - h for t in target])
                  for h in (0, Fraction(1, 2)))
    assert cost == ambient
    h = word[0] % 1
    assert h in (0, Fraction(1, 2))
    assert all((v - h).denominator == 1 for v in word)
    assert sum(v - h for v in word) % 2 == 0
    return cost, sum(v * v for v in word)


def main():
    for n in (4, 8, 16):
        targets = [
            [Fraction(0)] * (2 * n),
            [Fraction(69, 10) + Fraction((i % 3) - 1, 15) for i in range(2 * n)],
            [Fraction(((i * 37 + 9) % 67) - 28, (i % 5) + 4) for i in range(2 * n)],
            [Fraction(1, 2)] * (2 * n),
        ]
        results = [check(n, t) for t in targets]
        assert results[1][1] > 2
        print(f"degree {n}, {len(targets)} targets, 32 exact child calls, "
              f"squared distances {[str(cost) for cost, _ in results]}, "
              f"translated witness energy {results[1][1]}")


if __name__ == "__main__":
    main()
