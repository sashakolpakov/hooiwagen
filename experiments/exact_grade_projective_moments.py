"""Recover the occupied signed orbits of an exact grade from degree-4k moments."""

from itertools import count

from flint import fmpq, fmpq_mat, fmpq_poly, fmpz
from folded_anchor_windows import reduce_rows
from native_pair_orbit_alias import (
    complete_small_shell,
    decode_mark,
    galois,
    hensel_root,
)


def coefficients(value, degree):
    return tuple(value[j] for j in range(degree))


def conjugate(value, angle, degree):
    return fmpq_poly(list(galois(coefficients(value, degree), angle)))


def exact_solve(columns, target):
    variables = len(columns)
    augmented = fmpq_mat([list(row) + [y] for row, y in zip(zip(*columns), target)])
    rref, rank = augmented.rref()
    if rank != variables or any(rref[j, j] != 1 for j in range(variables)):
        return None
    return tuple(rref[j, variables] for j in range(variables))


def gram_relations(source, cap, cyclotomic):
    degree = cyclotomic.degree()
    gram = [[fmpq_poly() for _ in range(cap + 1)] for _ in range(cap + 1)]
    for word in source:
        f = fmpq_poly(list(word))
        a = f * f % cyclotomic
        b = conjugate(f, 3, degree) * conjugate(f, -1, degree) % cyclotomic
        row = [(a ** (cap - j) * b**j) % cyclotomic for j in range(cap + 1)]
        for i, u in enumerate(row):
            bar = conjugate(u, -1, degree)
            for j, v in enumerate(row):
                gram[i][j] += bar * v % cyclotomic
    return relations_from_gram(gram, cyclotomic)


def relations_from_gram(gram, cyclotomic):
    """Return the least monic relation, or None if the moment rank is full."""
    cap = len(gram) - 1
    degree = cyclotomic.degree()
    if gram[0][0].is_zero():
        return [fmpq_poly([1])]
    for order in range(1, cap + 1):
        columns = []
        for j in range(order):
            for shift in range(degree):
                unit = fmpq_poly([0] * shift + [1])
                columns.append(
                    tuple(
                        x
                        for row in gram
                        for x in coefficients(row[j] * unit % cyclotomic, degree)
                    )
                )
        target = tuple(-x for row in gram for x in coefficients(row[order], degree))
        solution = exact_solve(columns, target)
        if solution is not None:
            return [
                fmpq_poly(list(solution[j : j + degree]))
                for j in range(0, len(solution), degree)
            ] + [fmpq_poly([1])]
    return None


def evaluate(coeffs, argument, modulus):
    value = 0
    for coeff in reversed(coeffs):
        value = (
            value * argument + int(coeff.p) * pow(int(coeff.q), -1, modulus)
        ) % modulus
    return value


def field_polynomial_roots(poly, grade, cyclotomic):
    degree = cyclotomic.degree()
    coeffs = [coefficients(value, degree) for value in poly]
    for aux in count(2 * degree + 1, 2 * degree):
        if not fmpz(aux).is_prime() or any(
            int(x.q) % aux == 0 for row in coeffs for x in row
        ):
            continue
        xi = next(x for x in range(1, aux) if pow(x, degree, aux) == aux - 1)
        reduced = [fmpq(evaluate(row, xi, aux)) for row in coeffs]
        roots = [x for x in range(aux) if evaluate(reduced, x, aux) == 0]
        if len(roots) == len(poly) - 1:
            break
    height = (2 * degree * (grade + 1)) ** (2 * degree + 2)
    precision, modulus = 1, aux
    while modulus <= (2 ** (degree + 2) * height**2) ** degree:
        precision += 1
        modulus *= aux
    xi = hensel_root(xi, aux, precision, degree, -1)
    reduced = [fmpq(evaluate(row, xi, modulus)) for row in coeffs]
    derivative = [i * x for i, x in enumerate(reduced) if i]
    recovered = []
    for root in roots:
        divisor_inverse = pow(evaluate(derivative, root, aux), -1, aux)
        current = aux
        for _ in range(1, precision):
            error = evaluate(reduced, root, aux * current)
            assert error % current == 0
            root += current * (-(error // current) * divisor_inverse % aux)
            current *= aux
        row = [pow(xi, j, modulus) for j in range(degree)] + [-root]
        basis = [[modulus] + [0] * degree] + [
            [-row[j] % modulus] + [int(i == j) for i in range(1, degree + 1)]
            for j in range(1, degree + 1)
        ]
        *numerator, denominator = reduce_rows(basis, 0.99)[0]
        assert denominator
        ratio = fmpq_poly([fmpq(x, denominator) for x in numerator])
        remainder = fmpq_poly()
        for term in reversed(poly):
            remainder = (remainder * ratio + term) % cyclotomic
        assert remainder.is_zero()
        recovered.append(ratio)
    return recovered, (aux, precision)


def mark_from_ratio(ratio, grade, cyclotomic):
    degree = cyclotomic.degree()
    bar = conjugate(ratio, -1, degree)
    positive = ratio * bar % cyclotomic
    real_basis = [fmpq_poly([1])]
    for j in range(1, degree // 2):
        v = fmpq_poly([0] * j + [1])
        real_basis.append(v + conjugate(v, -1, degree))
    columns = [
        coefficients((conjugate(v, 3, degree) - positive * v) % cyclotomic, degree)
        + (v[0],)
        for v in real_basis
    ]
    solution = exact_solve(columns, [0] * degree + [grade])
    assert solution is not None
    norm = sum((c * v for c, v in zip(solution, real_basis)), fmpq_poly())
    mark = coefficients(norm * norm * bar % cyclotomic, degree)
    assert all(x.q == 1 for x in mark)
    return tuple(int(x.p) for x in mark)


if __name__ == "__main__":
    n, prime, root, grade = 16, 641, 160, 4
    source, _ = complete_small_shell(n, prime, root)
    cyclotomic = fmpq_poly([1] + [0] * (n - 1) + [1])
    assert gram_relations((), 2, cyclotomic) == [fmpq_poly([1])]
    assert gram_relations(source, 2, cyclotomic) is None
    polynomial = gram_relations(source, 3, cyclotomic)
    assert len(polynomial) == 4
    ratios, lift = field_polynomial_roots(polynomial, grade, cyclotomic)
    marks = {mark_from_ratio(ratio, grade, cyclotomic) for ratio in ratios}
    decoded = [decode_mark(mark, grade, prime, root)[0] for mark in marks]
    assert len(marks) == 3 and all(len(words) == 32 for words in decoded)
    assert set().union(*decoded) == source
    print(
        f"Degree-8 moment test detected overflow. Degree-12 moments gave three ratios using {lift[0]}^{lift[1]}."
    )
    print(
        f"Trace-normalized ratio lifts recovered all {len(source)} words without separate norm moments."
    )
