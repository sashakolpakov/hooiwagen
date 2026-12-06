"""Read mixed marked moments with one scalar weighted transfer at each embedding."""

from collections import defaultdict
from itertools import count, pairwise, product
from math import comb, isqrt, prod
from random import Random

from exact_grade_projective_moments import (
    field_polynomial_roots,
    mark_from_ratio,
    relations_from_gram,
)
from flint import fmpq_poly, fmpz
from native_pair_orbit_alias import decode_mark
from rounded_projective_transfer import acquire_grams, native_dag


def finite_differences(power, shift):
    row = [(i - shift) ** power for i in range(power + 1)]
    result = []
    while row:
        result.append(row[0])
        row = [b - a for a, b in pairwise(row)]
    return result


def acquire_moments(rows, radius, degree, mass_bound, price, signed=False):
    """Integer additive readings with a bound on total absolute base weight."""
    dimensions = len(rows)
    base = degree + 1
    places = [base**i for i in range(dimensions - 1)] + [0]
    marker = degree * max(places) + 1
    codes = [marker + position for position in places]
    shifts = [[radius * abs(x) for x in row] for row in rows]
    maximum = 2 * max(map(sum, shifts))
    size = (mass_bound * (maximum + 1) ** degree).bit_length() + 1
    radix = 1 << size
    bits = size * (degree * max(codes) + 1)
    modulus = 1 << bits

    def weight(site, digit):
        factors = []
        for row, shift, index in zip(rows, shifts, codes):
            exponent = shift[site] + row[site] * digit
            factors.append(
                sum(
                    comb(exponent, j) << (j * size * index)
                    for j in range(min(exponent, degree) + 1)
                )
            )
        return prod(factors) & (modulus - 1)

    packed = price(weight, modulus)
    assert 0 <= packed < modulus
    digits = None
    if signed:
        digits = []
        for _ in range(degree * max(codes) + 1):
            digit = packed & (radix - 1)
            digit = digit if 2 * digit < radix else digit - radix
            digits.append(digit)
            packed = (packed - digit) >> size

    def moment(exponents):
        if sum(exponents) > degree:
            raise ValueError("The requested moment exceeds the packed degree")
        expansions = [finite_differences(j, sum(s)) for j, s in zip(exponents, shifts)]
        total = 0
        for indices in product(*(range(j + 1) for j in exponents)):
            index = sum(j * code for j, code in zip(indices, codes))
            coefficient = (
                digits[index]
                if digits is not None
                else (packed >> (index * size)) & (radix - 1)
            )
            total += coefficient * prod(a[j] for a, j in zip(expansions, indices))
        return total

    return moment, bits


def price_edges(edges, weight, modulus):
    active = {(0, 0): 1}
    for site, layer in enumerate(edges):
        dst = defaultdict(int)
        values = {digit: weight(site, digit) for digit in {e[1] for e in layer}}
        for source, digit, target in layer:
            dst[target] = (dst[target] + active[source] * values[digit]) & (modulus - 1)
        active = dst
    return sum(active.values()) % modulus


def test_integer_prices():
    rng = Random(641)
    for trial in range(80):
        width, directions, degree = (
            rng.randrange(1, 6),
            rng.randrange(1, 5),
            rng.randrange(1, 5),
        )
        bound = rng.choice((7, 10**25))
        rows = [
            [rng.randrange(-bound, bound + 1) for _ in range(width)]
            for _ in range(directions)
        ]
        signed = bool(trial % 2)
        words = [
            (
                rng.randrange(-16 if signed else 0, 17),
                [rng.randrange(-2, 3) for _ in range(width)],
            )
            for _ in range(trial % 12)
        ]

        def price(weight, modulus, words=words):
            return (
                sum(
                    mult * prod(weight(i, a) for i, a in enumerate(word))
                    for mult, word in words
                )
                % modulus
            )

        moment, _ = acquire_moments(
            rows, 2, degree, sum(abs(w) for w, _ in words), price, signed=signed
        )
        for exponents in product(range(degree + 1), repeat=directions):
            if sum(exponents) > degree:
                continue
            expected = sum(
                mult
                * prod(
                    sum(a * b for a, b in zip(row, word)) ** k
                    for row, k in zip(rows, exponents)
                )
                for mult, word in words
            )
            assert moment(exponents) == expected
    print(
        "80 exact scalar-packing controls, including signed readings of height 10^25."
    )


def acquire_field_gram(n, grade, order, mass_bound, price):
    labels = [
        (2 * (order - j) + i, 2 * (order - i) + j, j, i)
        for i, j in product(range(order + 1), repeat=2)
    ]
    coefficients = [[0] * n for _ in labels]
    product_modulus = 1
    calls = max_bits = 0
    for aux in count(2 * n + 1, 2 * n):
        if not fmpz(aux).is_prime():
            continue
        root = next(x for x in range(1, aux) if pow(x, n, aux) == aux - 1)
        embeddings = []
        for angle in range(1, 2 * n, 2):
            value = pow(root, angle, aux)
            rows = [[pow(value, k * j, aux) for j in range(n)] for k in (1, -1, 3, -3)]
            rows = [[x if 2 * x < aux else x - aux for x in row] for row in rows]
            moment, bits = acquire_moments(
                rows, isqrt(grade), 4 * order, mass_bound, price
            )
            embeddings.append((value, [moment(alpha) % aux for alpha in labels]))
            calls += 1
            max_bits = max(bits, max_bits)
        inverse_n = pow(n, -1, aux)
        crt = pow(product_modulus, -1, aux)
        for i, row in enumerate(coefficients):
            for j, previous in enumerate(row):
                residue = (
                    inverse_n
                    * sum(
                        values[i] * pow(value, -j, aux) for value, values in embeddings
                    )
                    % aux
                )
                row[j] += product_modulus * ((residue - previous) * crt % aux)
        product_modulus *= aux
        if product_modulus > 2 * mass_bound * grade ** (4 * order):
            break
    field = [
        fmpq_poly([x if 2 * x < product_modulus else x - product_modulus for x in row])
        for row in coefficients
    ]
    return [field[i : i + order + 1] for i in range(0, len(field), order + 1)], (
        calls,
        max_bits,
    )


def test_native_embedding():
    n, p, root, grade = 16, 47809, 21588, 8
    weights = [pow(root, j, p) for j in range(n)]
    edges, stats = native_dag(weights, p, grade)
    mass_bound = sum(
        comb(n, j) * comb(grade, j) * 2**j for j in range(min(n, grade) + 1)
    )
    gram, (calls, bits) = acquire_field_gram(
        n,
        grade,
        1,
        mass_bound,
        lambda weight, modulus: price_edges(edges, weight, modulus),
    )
    cyclotomic = fmpq_poly([1] + [0] * (n - 1) + [1])
    polynomial = relations_from_gram(gram, cyclotomic)
    assert len(polynomial) == 2
    ratios, _ = field_polynomial_roots(polynomial, grade, cyclotomic)
    mark = mark_from_ratio(ratios[0], grade, cyclotomic)
    recovered, _ = decode_mark(mark, grade, p, root)
    assert len(recovered) == 32 == stats["words"]
    grams, _ = acquire_grams(weights, p, grade, 1)
    assert gram == grams[1]
    print(
        f"{calls} scalar weighted passes, at most {bits} modulus bits each, priced the order-one field Gram and recovered 32 words."
    )


if __name__ == "__main__":
    test_integer_prices()
    test_native_embedding()
