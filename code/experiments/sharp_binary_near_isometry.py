"""Check the sign iteration, field norm bounds and parent weights exactly."""

from flint import fmpq, fmpz_poly


def iteration_count(degree):
    value = fmpq(1, degree)
    target = 1 - fmpq(1, degree**2)
    count = 0
    while value < target:
        value = (3 * value - value**3) / 2
        count += 1
    assert count <= 8 * (degree.bit_length() - 1)
    return count


def sign_numerator(degree, count, modulus):
    x = fmpz_poly([0, 1])
    numerator = x - x ** (degree - 1)
    exponent = 1
    for _ in range(count):
        numerator = ((numerator * (3 << (2 * exponent))) - (numerator**3 % modulus)) % modulus
        exponent = 3 * exponent + 1
    assert exponent == (3 ** (count + 1) - 1) // 2
    assert all(numerator[j] == 0 for j in range(0, degree, 2))
    return numerator, exponent


def replay():
    weight = fmpz_poly([1])
    total_exponent = 0
    x = fmpz_poly([0, 1])
    for depth, degree in enumerate((4, 8, 16), start=1):
        modulus = x**degree + 1
        count = iteration_count(degree)
        numerator, exponent = sign_numerator(degree, count, modulus)
        factor = (2 << exponent) + numerator
        integral_norm = modulus.resultant(factor)
        denominator_squared = 1 << (2 * exponent * degree)
        assert integral_norm > 0
        assert integral_norm**2 > 3**degree * denominator_squared
        assert (integral_norm**2 * degree ** (2 * degree)
                < (3 * degree**2 + 2) ** degree * denominator_squared)

        lifted_weight = sum((weight[j] * x ** (2 * j) for j in range(len(weight))), fmpz_poly())
        weight = (factor * lifted_weight) % modulus
        total_exponent += exponent
        assert weight[0] == 1 << (total_exponent + depth)
        assert weight[1] > 0
        print(f"degree={degree} iterations={count} factor_denominator_bits={exponent + 1} "
              f"integral_weight_denominator_clearing_bits={total_exponent + 1} "
              f"unscaled_minimum_squared={2**depth} norm_bounds_verified=True")


if __name__ == "__main__":
    replay()
