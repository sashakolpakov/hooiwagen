"""Check an entire small-period signed Gram on an implicit native pair chart."""

from functools import cache
from math import comb, lcm

from flint import fmpz


@cache
def power_sum(last, degree):
    if degree == 0:
        return last
    numerator = (last + 1) ** (degree + 1) - 1
    numerator -= sum(comb(degree + 1, j) * power_sum(last, j) for j in range(degree))
    value, remainder = divmod(numerator, degree + 1)
    assert remainder == 0
    return value


def difference_power(count, step, degree):
    if degree == 0:
        return count**2
    if degree % 2:
        return 0
    return (
        2
        * step**degree
        * (count * power_sum(count - 1, degree) - power_sum(count - 1, degree + 1))
    )


def is_nonpositive(matrix):
    """Test a symmetric integer form by fraction-free elimination of its negative."""
    current = [[-v for v in row] for row in matrix]
    previous = 1
    while current:
        n = len(current)
        if any(current[i][i] < 0 for i in range(n)):
            return False
        diagonal = next((i for i in range(n) if current[i][i] > 0), None)
        if diagonal is None:
            return not any(any(row) for row in current)
        free = [i for i in range(n) if i != diagonal]
        pivot = current[diagonal][diagonal]
        nxt = []
        for i in free:
            row = []
            for j in free:
                numerator = (
                    current[i][j] * pivot - current[i][diagonal] * current[diagonal][j]
                )
                entry, remainder = divmod(numerator, previous)
                assert remainder == 0
                row.append(entry)
            nxt.append(row)
        current = nxt
        previous = pivot
    return True


def main():
    a = 1048600
    prime = a**4 + 1
    assert fmpz(prime).is_prime() and pow(a, 4, prime) == prime - 1
    minimum = a * a + 1
    assert 2 * (a - 1) ** 2 > minimum
    c = a // 2
    length = a // 16
    assert 2 * max((c + length - 1) ** 2, c * c + 1) < minimum
    features = [(m, r, deg) for m in range(2, 8) for r in range(m) for deg in range(3)]

    def entry(left, right):
        m, r, deg = left
        p, s, exp = right
        period = lcm(m, p)
        origin = next(
            (j for j in range(period) if (c + j) % m == r and (c + j) % p == s), None
        )
        if origin is None:
            return 0
        count = 1 + (length - 1 - origin) // period
        exponent = deg + exp
        # Four times the signed guard at d=j-k is 4-8ad-(4+B)d².
        return (
            4 * difference_power(count, period, exponent)
            - 8 * a * difference_power(count, period, exponent + 1)
            - (4 + minimum) * difference_power(count, period, exponent + 2)
        )

    matrix = [[entry(x, y) for y in features] for x in features]
    assert is_nonpositive(matrix)
    count = length**2
    print(f"native p={prime}, squared minimum {minimum}")
    print(f"{length} true records among {count} chart pairs")
    print(
        f"exact negative semidefinite guard on all {len(features)} degree-two key marks"
    )


if __name__ == "__main__":
    main()
