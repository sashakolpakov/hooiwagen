"""Check an exact obstruction to minimum-trace rounding in Z[zeta_13]."""
from fractions import Fraction


ORDER = 13
DENOMINATOR = 1300
NUMERATORS = (-495, -99, -792, -396, -1188, -693, -1089, -594, 0, -891, -990, -297, -198)


def determinant(matrix):
    a = [row.copy() for row in matrix]
    sign, previous = 1, 1
    for k in range(len(a) - 1):
        pivot = next((i for i in range(k, len(a)) if a[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
            sign = -sign
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                numerator = a[k][k] * a[i][j] - a[i][k] * a[k][j]
                a[i][j], remainder = divmod(numerator, previous)
                assert remainder == 0
            a[i][k] = 0
        previous = a[k][k]
    return sign * a[-1][-1]


def field_norm(numerators):
    # Multiplication by zeta rotates each row before reducing the final digit.
    rotated = list(numerators)
    matrix = []
    for _ in range(ORDER - 1):
        matrix.append([value - rotated[-1] for value in rotated[:-1]])
        rotated = rotated[-1:] + rotated[:-1]
    return Fraction(determinant(matrix), DENOMINATOR ** (ORDER - 1))


def common_shift_options():
    x = [Fraction(z, DENOMINATOR) for z in NUMERATORS]
    half = Fraction(1, 2)
    cuts = sorted({(half - value) % 1 for value in x})
    for i, left in enumerate(cuts):
        right = cuts[(i + 1) % len(cuts)] + int(i + 1 == len(cuts))
        shift = (left + right) / 2
        integer = [(value + shift + half).__floor__() for value in x]
        quotient = tuple(value - integer[-1] for value in integer)
        residual = [z - DENOMINATOR * q for z, q in zip(NUMERATORS, quotient, strict=True)]
        centered_content = ORDER * sum(z*z for z in residual) - sum(residual) ** 2
        yield centered_content, quotient, field_norm(residual)


def main():
    options = sorted(common_shift_options())
    centered_content, quotient, norm = options[0]
    assert len(options) == ORDER
    assert quotient == (0,) * ORDER and norm > 1
    assert centered_content == 23189166 < options[1][0] == 23391966
    _, better, better_norm = min(options, key=lambda option: option[2])
    assert better == (0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0)
    assert 0 < better_norm < 1
    print(f"Unique minimum-trace quotient {quotient} has norm {norm}")
    print(f"The common-shift quotient {better} has norm {better_norm}")


if __name__ == "__main__":
    main()
