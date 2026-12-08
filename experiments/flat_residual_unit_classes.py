"""Check the base ideal and coefficient costs in the residual class comparison."""

from math import gcd


def multiply(left, right, degree):
    """Multiply sparse power-basis polynomials with X**degree = -1."""
    result = {}
    for i, a in left.items():
        for j, b in right.items():
            quotient, index = divmod(i + j, degree)
            result[index] = result.get(index, 0) + (-1) ** quotient * a * b
    return {i: a for i, a in result.items() if a}


def field_norm(poly, degree):
    """Take relative norms down the dyadic tower with integer arithmetic."""
    if degree == 1:
        return poly.get(0, 0)
    conjugate = {i: (-1) ** i * a for i, a in poly.items()}
    product = multiply(poly, conjugate, degree)
    assert all(i % 2 == 0 for i in product)
    return field_norm({i // 2: a for i, a in product.items()}, degree // 2)


def check_base():
    prime, root = 257, 9
    words = ({0: 1, 1: -1, 8: -1}, {0: 1, 4: -1, 29: 1})
    assert pow(root, 64, prime) == prime - 1
    assert all(sum(c * pow(root, i, prime) for i, c in w.items()) % prime == 0 for w in words)
    norms = [abs(field_norm(w, 64)) for w in words]
    assert norms == [1707203969, 962076673] and gcd(*norms) == prime
    print(f"degree 64: two shortest words generate the ideal of norm {gcd(*norms)}")


def check_extension(n):
    step, sites = n // 64, n // 256
    base_word = {0: 1, step: -1, 8 * step: -1}
    second_word = {0: 1, 4 * step: -1, 29 * step: 1}
    generator = dict.fromkeys(range(n), 1)
    for word in (base_word, second_word):
        winner = multiply(generator, word, n)
        assert len(winner) == n and all(v % 2 for v in winner.values())
    max_cost = 0
    for mask in range(1 << sites):
        trace_two = {0: 1}
        for i in range(1, sites + 1):
            if mask & (1 << (i - 1)):
                trace_two[i] = trace_two[n - i] = 1
        product = multiply(base_word, trace_two, n)
        assert abs(product[0]) == 1 and sum(product.values()) % 2
        cost = 4 * sum(v * v for v in product.values())
        assert cost == 12 * (1 + 2 * mask.bit_count())
        assert 5 * cost < 3 * n
        max_cost = max(max_cost, cost)
    print(f"degree {n}: {1 << sites} primitive competitors checked, "
          f"maximum coefficient energy {max_cost}, winning associates have energy at least {n}")


if __name__ == "__main__":
    check_base()
    for degree in (256, 512, 1024, 2048):
        check_extension(degree)
