"""Learn a two-direction native sign chart from its first four score moments."""

from fractions import Fraction
from math import comb, isqrt

from flint import fmpz

N = 128
P = 59_649_589_127_497_217
D = 1 << (N // 2)


def score_moments(increments, offset):
    moments = [offset**j for j in range(5)]
    for weight in increments:
        powers = [weight**j for j in range(5)]
        moments = [
            moments[j]
            + sum(comb(j, k) * moments[k] * powers[j - k] for k in range(j + 1))
            for j in range(5)
        ]
    return [Fraction(value, moments[0]) for value in moments]


def exact_sqrt(value):
    assert value.denominator == 1 and value >= 0
    answer = isqrt(value.numerator)
    assert answer**2 == value
    return answer


def recover_steps(moments):
    mean = moments[1]
    variance = moments[2] - mean**2
    fourth = sum(comb(4, k) * (-mean) ** (4 - k) * moments[k] for k in range(5))
    two = variance / Fraction(D**2 - 1, 12)
    four = (fourth - 3 * variance**2) / Fraction(1 - D**4, 120)
    gap = exact_sqrt(2 * four - two**2)
    return exact_sqrt((two - gap) / 2), exact_sqrt((two + gap) / 2)


def floor_sum(length, modulus, slope, offset):
    total = 0
    while True:
        q, slope = divmod(slope, modulus)
        total += q * length * (length - 1) // 2
        q, offset = divmod(offset, modulus)
        total += q * length
        high = slope * length + offset
        if high < modulus:
            return total
        length, offset = divmod(high, modulus)
        slope, modulus = modulus, slope


def main():
    assert fmpz(P).is_prime() and pow(2, N, P) == P - 1
    left = (37, 35)
    right = (2 * D + 19, 19)
    origin = (0, D**2 - 1)
    assert left[0] * right[1] != left[1] * right[0]
    pack = 8 * D**2
    steps = tuple(a + pack * b for a, b in (left, right))
    increments = [step << i for step in steps for i in range(N // 2)]
    moments = score_moments(increments, origin[0] + pack * origin[1])

    recovered = recover_steps(moments)
    assert sorted(step << j for step in recovered for j in range(N // 2)) == sorted(
        increments
    )
    shift = moments[1] - Fraction(sum(recovered) * (D - 1), 2)
    assert shift.denominator == 1
    assert divmod(shift.numerator, pack) == origin[::-1]
    decoded = [divmod(value, pack)[::-1] for value in recovered]
    assert sorted(decoded) == sorted((left, right))
    aligned = sorted(decoded, key=lambda direction: direction[0] - direction[1])
    assert [a - b for a, b in aligned] == [2, 2 * D]

    target = ((D**2 - 1) * pow(2, -1, P)) % P
    count = floor_sum(D, P, D, D - 1 - target) - floor_sum(D, P, D, -1 - target)
    assert count == 1 + (D**2 - 1 - target) // P
    index = target
    word = [2 * ((index >> i) & 1) - 1 for i in range(N)]
    assert sum(digit**2 for digit in word) == N
    assert sum(digit * pow(2, i, P) for i, digit in enumerate(word)) % P == 0
    print(f"native degree {N}, signings {D**2}, learnt directions {aligned}")
    print(
        f"native chart count {count}; verified an original word of squared length {N}"
    )
    print(f"two mixed directions give 4 jumps; one shift needs at least {2 * D}")


if __name__ == "__main__":
    main()
