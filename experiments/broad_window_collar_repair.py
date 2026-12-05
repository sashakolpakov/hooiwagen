"""Certify an ordinary raw-moment window with one repaired physical exception."""

from functools import cache
from math import comb, factorial

from flint import fmpq, fmpq_poly, fmpz

P = 59649589127497217
N = 128
GRADE = 12
LOW = 37
LOW_WEIGHTS = tuple(2**i for i in range(LOW))
HIGH = 2**54
MID = 2**53
BOUND = HIGH + sum(LOW_WEIGHTS)
EXCEPTION = MID + 2 ** (GRADE - 1) - 1
X = fmpq_poly([0, 1])


@cache
def coefficients(degree):
    return [factorial(i) for i in range(degree + 1)]


def exponential(weight, degree):
    return fmpq_poly([fmpq(weight**i, f) for i, f in enumerate(coefficients(degree))])


def expectation(q, series, degree):
    return sum(q[i] * series[i] * coefficients(degree)[i] for i in range(degree + 1))


def suffixes(degree, keep_layers):
    table = [fmpq_poly([1])] + [fmpq_poly()] * GRADE
    layers = [table] if keep_layers else None
    for weight in reversed(LOW_WEIGHTS):
        local = exponential(weight, degree)
        table = [table[0]] + [
            table[k] + (local * table[k - 1]).truncate(degree + 1)
            for k in range(1, GRADE + 1)
        ]
        if layers is not None:
            layers.append(table)
    return layers[::-1] if layers is not None else table


def combine(low, degree):
    high = (exponential(HIGH, degree) * low[GRADE - 1]).truncate(degree + 1)
    return low[GRADE] + high + exponential(EXCEPTION, degree)


def guard_search(guard):
    degree = 8
    tails = suffixes(degree, True)
    source = combine(tails[0], degree)
    mass = expectation(guard, source, degree)
    assert 3 < mass < 4
    exceptional = []
    visits = 0

    def walk(i, grade, score, high):
        nonlocal visits
        visits += 1
        partial = (exponential(score, degree) * tails[i][grade]).truncate(degree + 1)
        if expectation(guard, partial, degree) < 1:
            return
        if i == LOW:
            assert grade == 0
            if BOUND <= 4 * score <= 3 * BOUND:
                exceptional.append((high, score))
            return
        walk(i + 1, grade, score, high)
        if grade:
            walk(i + 1, grade - 1, score + LOW_WEIGHTS[i], high)

    walk(0, GRADE, 0, 0)
    walk(0, GRADE - 1, HIGH, 1)
    visits += 1
    g = guard(EXCEPTION)
    if g >= 1 and BOUND <= 4 * EXCEPTION <= 3 * BOUND:
        exceptional.append((2, EXCEPTION))
    assert exceptional == [(2, EXCEPTION)] and visits == 3
    return exceptional, mass, visits


def binomial_tail(degree):
    y = X / BOUND
    value = fmpq_poly()
    for k in range((degree + 1) // 2, degree + 1):
        value += comb(degree, k) * y**k * (1 - y) ** (degree - k)
    return value


def nearest(value):
    return int((value + fmpq(1, 2)).floor())


def run():
    assert fmpz(P).is_prime()
    assert pow(2, N, P) == P - 1
    assert BOUND < P // 2 and HIGH >= MID
    assert 4 * sum(LOW_WEIGHTS) < BOUND < 4 * EXCEPTION < 3 * BOUND < 4 * HIGH
    y = X / BOUND
    guard = (fmpq(16, 3) * y * (1 - y)) ** 4
    exceptional, guard_mass, visits = guard_search(guard)
    degree = 511
    nominal = binomial_tail(degree)
    moments = combine(suffixes(degree + 1, False), degree + 1)
    count = expectation(nominal, moments, degree + 1)
    marked = expectation(nominal * X, moments, degree + 1)
    for _, score in exceptional:
        correction = int(MID <= score <= P // 2) - nominal(score)
        count += correction
        marked += score * correction
    total = comb(LOW, GRADE) + comb(LOW, GRADE - 1) + 1
    assert 16 * (total * BOUND) ** 2 * fmpq(3, 4) ** degree < 1
    exact_count = comb(LOW, GRADE - 1) + 1
    exact_marked = (
        comb(LOW, GRADE - 1) * HIGH
        + comb(LOW - 1, GRADE - 2) * sum(LOW_WEIGHTS)
        + EXCEPTION
    )
    assert nearest(count) == exact_count and nearest(marked) == exact_marked
    print(
        f"Native degree {N}, p={P}, omega=2, grade {GRADE}, "
        f"distinct input words {total}, window count {exact_count}"
    )
    print(
        f"Exact first wrapped moment {exact_marked}, guard mass "
        f"{float(guard_mass):.8g}, {visits} prefix calls, {len(exceptional)} repair"
    )


if __name__ == "__main__":
    run()
