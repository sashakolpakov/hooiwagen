"""Read the first Gaussian orbit from one unmarked additive binary histogram."""

from collections import Counter
from functools import cache
from itertools import product

import sympy as sp


def add_binary_digit(histogram, coefficient, prime):
    result = Counter(histogram)
    for key, count in histogram.items():
        result[(key + coefficient) % prime] += count
    return result


def remove_binary_digit(histogram, coefficient, prime):
    """Recover the bit-zero histogram H from C(t)=H(t)+H(t-d)."""
    coefficient %= prime
    if coefficient == 0:
        assert all(value % 2 == 0 for value in histogram.values())
        return {key: value // 2 for key, value in histogram.items()}
    inverse = pow(coefficient, -1, prime)
    ordered = sorted((key * inverse % prime, key) for key in histogram)
    # An absent label has zero mass even after a zero-bit restriction.
    # Rotate the list to start immediately after a gap in this cyclic order.
    for start, (place, _) in enumerate(ordered):
        if (place - ordered[start - 1][0]) % prime != 1:
            break
    else:
        raise AssertionError("the explicit small-support verifier needs a gap")
    result = {}
    for _, key in ordered[start:] + ordered[:start]:
        value = histogram[key] - result.get((key - coefficient) % prime, 0)
        assert value >= 0
        if value:
            result[key] = value
    assert add_binary_digit(result, coefficient, prime) == histogram
    return result


def gaussian_fixture():
    # The native input is Z[i], x+2y=0 mod 5, with coefficient energy.
    # Its written native basis has a word of energy 5, bounding each digit by 2.
    cap = 5
    prime = 1_000_003
    assert sp.isprime(prime)
    scale, radix = 32, 11
    physical = []
    weights = []
    for axis, direction in enumerate((1, sp.I)):
        for digit in range(-2, 3):
            physical.append(direction * digit)
            residual = radix**axis + radix**2 * (axis + 1) * digit
            weights.append(digit**2 + scale * residual)
    # The independent wrap bits encode -4+b0+2b1+4b2.
    for place in range(3):
        weights.append(-scale * radix**2 * 5 * 2**place)
        physical.append(0)
    offset = scale * (-1 - radix + radix**2 * 5 * 4)
    low = offset + sum(min(0, weight) for weight in weights)
    high = offset + sum(max(0, weight) for weight in weights)
    assert max(abs(low), abs(high), cap) < prime // 2
    histogram = {offset % prime: 1}
    for weight in weights:
        histogram = add_binary_digit(histogram, weight, prime)
    assert sum(histogram.values()) == 2 ** len(weights)
    return cap, prime, physical, weights, low, high, histogram


def run():
    cap, prime, physical, weights, low, high, histogram = gaussian_fixture()
    energy = next(value for value in range(1, cap + 1) if histogram.get(value))
    multiplicity = histogram[energy]
    assert multiplicity == 4

    @cache
    def bit_zero_table(indices):
        if not indices:
            return histogram
        return remove_binary_digit(
            bit_zero_table(indices[:-1]), weights[indices[-1]], prime
        )

    @cache
    def bit_product(indices):
        key = (energy - sum(weights[index] for index in indices)) % prime
        return bit_zero_table(indices).get(key, 0)

    active = [index for index, coefficient in enumerate(physical) if coefficient]

    def expect_monomial(conjugate_factors):
        total = 0
        for indices in product(active, repeat=len(conjugate_factors)):
            term = bit_product(tuple(sorted(set(indices))))
            for index, conjugate in zip(indices, conjugate_factors):
                coeff = physical[index]
                term *= sp.conjugate(coeff) if conjugate else coeff
            total += term
        return sp.expand(total / sp.Integer(multiplicity))

    power = expect_monomial((False, True))
    moment_one = expect_monomial((False, False, False, False))
    moment_three = expect_monomial((True, False, False, True))
    recovered_fourth = sp.simplify(moment_one * moment_three / power**2)
    symbol = sp.Symbol("z")
    roots = sp.ground_roots(symbol**4 - recovered_fourth, symbol, extension=sp.I)
    recovered = {(int(sp.re(root)), int(sp.im(root))) for root in roots}
    assert all(value == 1 for value in roots.values())

    components = [
        [int(part(coefficient)) for coefficient in physical]
        for part in (sp.re, sp.im)
    ]

    @cache
    def coordinate_moment(axes):
        domains = [[i for i, value in enumerate(components[a]) if value]
                   for a in axes]
        total = 0
        for indices in product(*domains):
            term = bit_product(tuple(sorted(set(indices))))
            for a, i in zip(axes, indices):
                term *= components[a][i]
            total += term
        return sp.Rational(total, multiplicity)

    gram = sp.Matrix(2, 2, lambda a, b: coordinate_moment((a, b)))
    assert gram.rank() == multiplicity // 2
    operators = []
    for a, b in ((0, 0), (0, 1), (1, 1)):
        projected = sp.Matrix(
            2, 2, lambda i, j: coordinate_moment(tuple(sorted((a, b, i, j))))
        )
        operators.append(projected * gram.inv())
    # On this input the first coordinate square already separates both rays.
    rational_recovery = set()
    for _, dimension, basis in operators[0].eigenvects():
        assert dimension == len(basis) == 1
        vector = basis[0]
        pivot = next(i for i, value in enumerate(vector) if value)
        xx, xy, yy = [(op * vector)[pivot] / vector[pivot] for op in operators]
        x = sp.sqrt(xx)
        y = xy / x
        assert y**2 == yy and x.is_Integer and y.is_Integer
        rational_recovery.update(((int(x), int(y)), (-int(x), -int(y))))
    assert rational_recovery == recovered

    direct = {
        (x, y)
        for x in range(-2, 3)
        for y in range(-2, 3)
        if 0 < x*x + y*y <= cap and (x + 2*y) % 5 == 0
    }
    assert recovered == direct
    assert {x*x + y*y for x, y in recovered} == {energy}
    print(f"{len(weights)} bits, {sum(histogram.values())} trials, "
          f"{len(histogram)} occupied scores; range [{low},{high}]")
    print(f"shell counts {[histogram.get(b, 0) for b in range(1, cap+1)]}; "
          f"{bit_product.cache_info().currsize} bit monomials")
    print(f"power {power}, quartics {moment_one} and {moment_three}, "
          f"fourth power {recovered_fourth}")
    print(f"both decoders recovered {sorted(recovered)}")


if __name__ == "__main__":
    run()
