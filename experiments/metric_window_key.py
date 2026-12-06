"""Check the large-energy window key from a rational Gram matrix."""

from fractions import Fraction
from itertools import product
from math import isqrt, lcm, prod

from sympy import Matrix, diag


def diagonal_coordinates(gram):
    lower, diagonal = gram.LDLdecomposition(hermitian=False)
    clear = lcm(*(Fraction(x).denominator for x in lower))
    coordinates = (clear * lower.T).applyfunc(int)
    rational_weights = [Fraction(x) / clear**2 for x in diagonal.diagonal()]
    scale = lcm(*(w.denominator for w in rational_weights))
    weights = tuple(int(scale * w) for w in rational_weights)
    assert coordinates.T * diag(*weights) * coordinates == scale * gram
    return coordinates, weights, scale


def encode(y, weights, cap, raw_weights, base):
    threshold = cap // 8
    piece_energy = piece_score = 0
    crossing_positions = []
    crossing_digits = []
    scores = []
    for i, (value, weight, raw_weight) in enumerate(zip(y, weights, raw_weights)):
        cost = weight * value**2
        if piece_energy + cost > threshold:
            crossing_positions.append(i)
            crossing_digits.append(value)
            scores.append(piece_score)
            piece_score = piece_energy = 0
        else:
            piece_energy += cost
            piece_score += raw_weight * value
    scores.append(piece_score)
    assert len(crossing_positions) <= 7
    # The replay retains the fixed-range components before the final affine packing.
    assert all(abs(score) < base ** (len(y) + 1) for score in scores)
    return tuple(crossing_positions), tuple(crossing_digits), tuple(scores)


def main():
    large = 2**70
    fixture = Matrix([[5, 2, -1, 1], [0, 5, 2, 1], [0, 0, 5, 1], [0, 0, 0, 5]])
    gram = fixture.T * diag(4 * large + 3, 3 * large + 5,
                            2 * large + 7, large + 11) * fixture / 37
    coords, weights, scale = diagonal_coordinates(gram)
    original = scale * gram
    upper = int(min(original.diagonal()))
    dim = len(weights)
    # This small audit enumerates the original coordinates through the input upper bound.
    inverse = original.inv()
    limits = [isqrt(int(upper * inverse[i, i])) for i in range(dim)]
    words = []
    for x in product(*(range(-v, v + 1) for v in limits)):
        if not any(x):
            continue
        v = Matrix(x)
        energy = int((v.T * original * v)[0])
        if energy <= upper:
            y = tuple(int(a) for a in coords * v)
            assert energy == sum(w * val**2 for w, val in zip(weights, y))
            words.append((energy, y))
    mu = min(energy for energy, _ in words)
    det = abs(int(coords.det()))
    quotient = coords.adjugate().applyfunc(lambda x: int(x) % det)
    base = 2 * dim * det * isqrt(upper) + 1
    raw_weights = [sum(base**j * int(quotient[j, i]) for j in range(dim)) for i in range(dim)]
    checks = 0

    def occupied(cap):
        nonlocal checks
        assert cap < 2 * mu
        checks += 1
        keys = [encode(y, weights, cap, raw_weights, base) for e, y in words if e <= cap]
        assert len(keys) == len(set(keys))
        return bool(keys)

    cap = 1
    previous = 0
    while not occupied(cap):
        previous, cap = cap, min(2 * cap, upper)
    while cap > previous + 1:
        middle = (previous + cap) // 2
        if occupied(middle):
            cap = middle
        else:
            previous = middle
    assert cap == mu
    winner = next(y for e, y in words if e == mu)
    assert sum(bool(v) for v in winner) >= 2
    print(f"scale {scale}, quotient index {det}, scaled minimum {mu}, checks {checks}")
    print(f"one transformed minimum {winner}, audited original box {prod(2*v+1 for v in limits)}")


if __name__ == "__main__":
    main()
