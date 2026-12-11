"""Compare exact coarse root trees with exhaustive quartic dyadic residue lists."""

from math import comb

from check_smaller_prime_metric_recovery import ring_product


ZERO = (0, 0, 0, 0)
ONE = (1, 0, 0, 0)
PI = (1, -1, 0, 0)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


def times(x, y):
    return tuple(ring_product(x, y))


def scale(x, integer):
    return tuple(a * integer for a in x)


def divide_pi(x):
    # (1-zeta)^-1 = (1+zeta+zeta^2+zeta^3)/2.
    numerator = ring_product(x, (1, 1, 1, 1))
    assert all(a % 2 == 0 for a in numerator)
    return tuple(a // 2 for a in numerator)


def pi_order(x, precision):
    order = 0
    while order < precision and sum(x) % 2 == 0:
        order += 1
        x = divide_pi(x)
    return order


def evaluate(coefficients, x):
    value = ZERO
    for coefficient in reversed(coefficients):
        value = add(times(value, x), coefficient)
    return value


def times_linear(coefficients, root):
    product = [ZERO] * (len(coefficients) + 1)
    for j, coefficient in enumerate(coefficients):
        product[j] = add(product[j], scale(times(root, coefficient), -1))
        product[j + 1] = add(product[j + 1], coefficient)
    return product


def shift_digit(coefficients, digit):
    """Coefficients after substituting digit + pi*T."""
    result = []
    power = ONE
    for j, coefficient in enumerate(coefficients):
        term = coefficient
        if digit:
            for k in range(j + 1, len(coefficients)):
                term = add(term, scale(coefficients[k], comb(k, j)))
        result.append(times(power, term))
        power = times(power, PI)
    return result


def root_prefixes(coefficients, fine, coarse):
    prefixes = set()
    stack = [(coefficients, fine, 0, 0)]
    while stack:
        polynomial, remaining, depth, label = stack.pop()
        content = min(pi_order(coefficient, remaining) for coefficient in polynomial)
        if content == remaining:
            if depth < coarse:
                prefixes.update(label + (i << depth) for i in range(1 << (coarse - depth)))
            else:
                prefixes.add(label % (1 << coarse))
            continue
        if depth == fine:
            continue
        for _ in range(content):
            polynomial = [divide_pi(coefficient) for coefficient in polynomial]
        for digit in (0, 1):
            if sum(evaluate(polynomial, scale(ONE, digit))) % 2 == 0:
                stack.append((shift_digit(polynomial, digit), remaining - content,
                              depth + 1, label + (digit << depth)))
    return prefixes


def exhaustive(coefficients, fine, coarse):
    residues = [ZERO]
    power = ONE
    for _ in range(fine):
        residues += [add(x, power) for x in residues]
        power = times(power, PI)
    good = [i for i, x in enumerate(residues) if pi_order(evaluate(coefficients, x), fine) == fine]
    return {i % (1 << coarse) for i in good}, len(good)


def main():
    pi_squared = times(PI, PI)
    # At J=4, the three closest distinct nonzero prefixes to zero have
    # valuations 3, 2, 2. Their monic cubic attains the sharp threshold 7.
    pi_cubed = times(pi_squared, PI)
    cubic = [ONE]
    for root in (pi_cubed, pi_squared, add(pi_squared, pi_cubed)):
        cubic = times_linear(cubic, root)
    cases = [
        ("quadratic unit roots", [scale(ONE, -1), ZERO, ONE], 12, 5),
        ("wildcard", times_linear(times_linear([ONE], ONE), ONE), 8, 6),
        ("no unit root or zero root", [ONE, ONE, ONE], 8, 4),
        ("nonmonic", [PI, ONE, PI], 8, 4),
        ("sharp equality", cubic, 7, 4),
        ("strict threshold", cubic, 8, 4),
    ]
    for description, polynomial, fine, coarse in cases:
        expected, count = exhaustive(polynomial, fine, coarse)
        assert root_prefixes(polynomial, fine, coarse) == expected
        if description == "sharp equality":
            assert len(expected) == 4
        if description == "strict threshold":
            assert len(expected) == 3
        print(f"{description}: {count} fine roots, {len(expected)} coarse classes")


if __name__ == "__main__":
    main()
