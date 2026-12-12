"""Decode two quartic field lines from small-modulus ratio histogram lists."""

from math import isqrt, lcm, prod

from coordinate_profile_lift import left_kernel
from flint import arb, fmpz_mat
from foreign_pair_field_line import CAP, ball, residue
from hermitian_scalar_profile_readout import FIELD_DEGREE, field_line_price
from native_mark_list_recovery import filter_weights
from sympy import QQ, I, Poly, sqrt, symbols

M = FIELD_DEGREE


def charged_sites():
    primes = [
        q
        for q in range(2 * M + 1, 258, 2 * M)
        if all(q % d for d in range(2, isqrt(q) + 1))
    ]
    return [(q, t) for q in primes for t in range(q) if pow(t, M, q) == q - 1]


def ratio_lists(paths, sites):
    total = sum(weight for _, _, weight in paths)
    reports = []
    for q, t in sites:
        powers = [pow(t, d, q) for d in range(M)]
        inverses = [0, *(pow(j, -1, q) for j in range(1, q))]
        masses = [arb(0) for _ in range(q)]
        for left, right, weight in paths:
            value = sum(x * p for x, p in zip(left, powers)) % q
            pivot = sum(x * p for x, p in zip(right, powers)) % q
            if pivot:
                masses[value * inverses[pivot] % q] += weight
        accepted = []
        for digit, mass in enumerate(masses):
            gap = 8 * mass - total
            if gap > 0:
                accepted.append(digit)
            else:
                assert gap < 0
        reports.append(accepted)
    return reports


def learn_form(sites, reports):
    degree = 2 * max(map(len, reports))
    width = M * (degree + 1)
    conditions = [
        (
            q,
            [
                pow(t, j, q) * pow(a, i, q) % q
                for i in range(degree + 1)
                for j in range(M)
            ],
        )
        for (q, t), allowed in zip(sites, reports)
        for a in allowed
    ]
    matrix = [list(values) for values in zip(*(values for _, values in conditions))]
    for i, (q, _) in enumerate(conditions):
        row = [0] * len(conditions)
        row[i] = -q
        matrix.append(row)
    basis = fmpz_mat(left_kernel(matrix, width)).hnf().lll()
    vector = tuple(map(int, basis.tolist()[0]))
    norm = sum(x * x for x in vector)
    assert any(vector)
    assert all(
        sum(x * y for x, y in zip(vector, values)) % q == 0 for q, values in conditions
    )
    modulus = prod(q for q, _ in sites)
    possible_errors = CAP ** (2 * M)
    evaluation_norm_squared = (degree + 1) * norm * (M * CAP) ** degree
    assert modulus**2 > possible_errors**2 * evaluation_norm_squared**M
    return vector, degree, modulus.bit_length(), norm


def linear_factors(vector, degree):
    variable = symbols("T")
    number_field = QQ.algebraic_field((1 + I) * sqrt(2) / 2)
    generator = number_field.unit
    powers = [generator**j for j in range(M)]
    coefficients = [
        sum(
            (
                number_field.convert(vector[M * i + j]) * power
                for j, power in enumerate(powers)
            ),
            number_field.zero,
        )
        for i in range(degree + 1)
    ]
    polynomial = Poly.from_list(
        list(reversed(coefficients)), variable, domain=number_field
    )
    _, factors = polynomial.factor_list()
    lines = []
    for factor, _ in factors:
        if factor.degree() != 1:
            continue
        first, second = factor.rep.to_list()
        root = -second / first
        words = list(reversed(root.to_list()))
        denominator = lcm(*(int(x.denominator) for x in words))
        numerator = [int(x * denominator) for x in words]
        numerator.extend([0] * (M - len(numerator)))
        lines.append((*numerator, denominator, *([0] * (3 * M - 1))))
    return lines


def main():
    weights = filter_weights()
    paths = [
        (word[0::2], word[1::2], weights[residue(word)])
        for energy, word in ball(CAP)
        if energy == CAP
    ]
    sites = charged_sites()
    reports = ratio_lists(paths, sites)
    vector, degree, bits, norm = learn_form(sites, reports)
    lines = linear_factors(vector, degree)
    found = set()
    nodes = 0
    for line in lines:
        words, count = field_line_price(line)
        found.update(words)
        nodes += count
    original = {word for e, word in ball(CAP) if e and not residue(word)}
    assert len(original) == 16 and all(
        sum(x * x for x in word) == CAP for word in original
    )
    assert found == original
    assert len(paths) == 5504 and len(lines) == 3
    assert (len(sites), sum(map(len, reports)), degree, bits, norm, nodes) == (
        44,
        88,
        4,
        297,
        50,
        55,
    )
    print(
        f"{len(paths)} ungated grade-seven paths, {len(sites)} auxiliary places, {sum(map(len, reports))} ratio entries"
    )
    print(
        f"CRT product {bits} bits; degree-{degree} form with squared coefficient length {norm}"
    )
    print(
        f"{len(lines)} field roots, {nodes} rank-four nodes, {len(found)} verified original minima"
    )


if __name__ == "__main__":
    main()
