"""Recover an original native trit cut via composite Laurent fingerprints."""

from itertools import combinations, product
from math import isqrt, lcm, prod
from random import Random

import numpy as np
from flint import fmpq_mat, fmpz_mat, fq_default_ctx, nmod_poly
from integral_laurent_fixture import (
    RAW,
    SCORE,
    WEIGHTS,
    C,
    E,
    M,
    N,
    basis,
    data_matrices,
    exact_audit,
    invariants,
    kernel,
    modular_image,
    native_evaluation,
    saturated,
    shell,
    stack,
)


class Cyclic:
    """Integral sums of coefficient rows reduced by a small numerical period."""

    modulus = 1 << 30

    def __init__(self, length):
        self.degree = length

    def power(self, exponent):
        row = np.zeros(self.degree, dtype=np.int64)
        row[exponent % self.degree] = 1
        return row

    def multiply(self, values, exponent):
        return np.roll(values, exponent, axis=1)


class Quotient:
    """An arbitrary monic quotient with a specified unit evaluation point."""

    def __init__(self, modulus, coefficients, point=None, inverse=None):
        self.modulus = modulus
        self.degree = len(coefficients) - 1
        self.polynomial = nmod_poly(coefficients, modulus)
        self.variable = nmod_poly([0, 1], modulus)
        self.powers = {}
        self.products = {}
        assert coefficients[0] == 1
        self.point = self.variable if point is None else point
        self.inverse = (
            nmod_poly([-c for c in coefficients[1:]], modulus)
            if inverse is None
            else inverse
        )
        assert self.point * self.inverse % self.polynomial == 1

    def vector(self, polynomial):
        row = [int(x) for x in polynomial]
        return np.asarray(row + [0] * (self.degree - len(row)), dtype=np.int64)

    def element(self, exponent):
        if exponent not in self.powers:
            base = self.point if exponent >= 0 else self.inverse
            self.powers[exponent] = pow(base, abs(exponent), self.polynomial)
        return self.powers[exponent]

    def power(self, exponent):
        return self.vector(self.element(exponent))

    def multiplication(self, exponent):
        if exponent not in self.products:
            value = self.element(exponent)
            rows = []
            for _ in range(self.degree):
                rows.append(self.vector(value))
                value = value * self.variable % self.polynomial
            self.products[exponent] = np.asarray(rows)
        return self.products[exponent]

    def multiply(self, values, exponent):
        return values @ self.multiplication(exponent)


def symmetric_lift(matrix, modulus):
    return fmpz_mat(
        [
            [(int(x) + modulus // 2) % modulus - modulus // 2 for x in row]
            for row in matrix.tolist()
        ]
    )


def reduced_coordinates(matrix, modulus):
    return fmpz_mat([[int(x) % modulus for x in row] for row in matrix.tolist()])


def sketch():
    pool = {}
    work = 0
    for period in range(2, 15):
        transfer = Cyclic(period)
        values, _, report = native_evaluation(transfer)
        pool[period] = symmetric_lift(values, transfer.modulus)
        work += report["digit transitions"]
    best = None
    for a, b in combinations(pool, 2):
        candidate = basis(stack(pool[a], pool[b]))
        index = prod(invariants(candidate))
        priority = (candidate.nrows(), index, -a - b)
        if best is None or priority > best[0]:
            best = priority, a, b, candidate
    assert best is not None
    _, a, b, lattice = best
    return lattice, (a, b), work


def certify_rational_span(lattice, rng):
    relations = kernel(lattice.transpose())
    bound = max(sum(abs(int(x)) for x in row) for row in relations.tolist())
    counts = [1] + [0] * E
    for _ in range(N):
        counts = [
            sum(
                counts[grade - digit * digit]
                for digit in range(-isqrt(grade), isqrt(grade) + 1)
            )
            for grade in range(E + 1)
        ]
    coefficient_cap = max(1, isqrt(E) * counts[E])
    precision = (coefficient_cap * bound).bit_length() + 1
    modulus = 1 << precision
    # Finite replay degree comfortably makes all fixed relations fingerprintable.
    degree = 42
    field_polynomial = fq_default_ctx(2, degree, "z").modulus()
    coefficients = [int(x) for x in field_polynomial]
    point_coefficients = [rng.randrange(2) for _ in range(degree)]
    assert any(point_coefficients)
    point = nmod_poly(point_coefficients, modulus)
    p2 = nmod_poly(coefficients, 2)
    u2 = nmod_poly(point_coefficients, 2)
    inverse = nmod_poly([int(x) for x in pow(u2, (1 << degree) - 2, p2)], modulus)
    defining = nmod_poly(coefficients, modulus)
    known_bits = 1
    while known_bits < precision:
        inverse = inverse * (2 - point * inverse) % defining
        known_bits *= 2
    assert degree * (modulus - 1) ** 2 < 1 << 63
    ring = Quotient(modulus, coefficients, point, inverse)
    evaluated, _, work = native_evaluation(ring)
    congruences = evaluated * relations.transpose()
    assert not any(int(x) % modulus for row in congruences.tolist() for x in row)
    return work["digit transitions"], degree, precision


def extension_coordinates(ambient):
    """An integral right inverse to the matrix of saturated row generators."""
    h, u = ambient.transpose().hnf(transform=True)
    rank = ambient.nrows()
    upper = fmpz_mat(h.tolist()[:rank]).transpose()
    inverse = fmpq_mat(upper).inv()
    assert all(x.denominator == 1 for row in inverse.tolist() for x in row)
    inverse = fmpz_mat([[int(x) for x in row] for row in inverse.tolist()])
    return fmpz_mat(u.tolist()[:rank]).transpose() * inverse


def columns(matrix, selection):
    return fmpz_mat([[row[j] for j in selection] for row in matrix.tolist()])


def recover_modulus(lattice, rng, selections):
    subbanks = []
    for selection in selections:
        subspace = basis(columns(lattice, selection))
        ambient = saturated(subspace)
        projection = extension_coordinates(ambient)
        current = subspace * projection
        subbanks.append(
            (selection, ambient, projection, abs(int(current.det())), current)
        )
    moduli = [bank[3] for bank in subbanks]
    modulus = lcm(*moduli)
    assert modulus == 6 and moduli == [6, 3, 2]
    degree, samples = 24, 96
    tests = 0
    changes = []
    for j in range(samples):
        coefficients = [1, *(rng.randrange(modulus) for _ in range(degree - 1)), 1]
        measured, grades, work = native_evaluation(Quotient(modulus, coefficients))
        for i, (selection, ambient, projection, index, current) in enumerate(subbanks):
            previous = basis(current)
            observed = reduced_coordinates(
                columns(measured, selection) * projection, index
            )
            current = basis(stack(previous, observed))
            if current != previous:
                changes.append((j + 1, i, abs(int(current.det()))))
                subbanks[i] = (selection, ambient, projection, index, current)
        tests += work["digit transitions"]
    learned = [basis(current * ambient) for _, ambient, _, _, current in subbanks]
    return learned, grades, tests, changes


def integral_section(lattice, forms):
    w, b, d = data_matrices(lattice, N, forms)
    normal, transform = w.hnf(transform=True)
    corners = [row for row in normal.tolist() if any(row)]
    where = [next(i for i, value in enumerate(row) if value) for row in corners]
    corner = fmpq_mat([[row[j] for j in where] for row in corners])
    multiplier = fmpq_mat([[b[j] for j in where]]) * corner.inv()
    assert all(x.denominator == 1 for x in multiplier.tolist()[0])
    multiplier = fmpz_mat([[int(x) for x in multiplier.tolist()[0]]])
    assert (multiplier * fmpz_mat(corners)).tolist() == [b]
    rep = (multiplier * fmpz_mat(transform.tolist()[: len(where)]) * d).tolist()[0]
    return rep, basis(kernel(w) * d)


def short_congruence(rep, directions):
    rational = saturated(directions)
    for modulus in range(2, 9):
        for weight in (1, 2):
            for sites in combinations(range(N), weight):
                for signs in product((1, -1), repeat=weight - 1):
                    form = [0] * N
                    for site, sign in zip(sites, (1, *signs)):
                        form[site] = sign
                    column = fmpz_mat([form]).transpose()
                    if any(row[0] % modulus for row in (directions * column).tolist()):
                        continue
                    if not any(
                        row[0] % modulus for row in (rational * column).tolist()
                    ):
                        continue
                    residue = sum(a * b for a, b in zip(rep, form)) % modulus
                    return modulus, form, residue
    raise AssertionError("No new short affine congruence")


def audit_window(learned, modulus, form, residue):
    center, directions = integral_section(learned, [(WEIGHTS, SCORE)])
    normals = kernel(directions.transpose())
    counts = [0, 0, 0]
    for f in shell(N, E):
        if sum(a * b for a, b in zip(WEIGHTS, f)) != SCORE:
            continue
        if (sum(a * b for a, b in zip(RAW, f)) - C) % M:
            continue
        counts[0] += 1
        difference = fmpz_mat([[x - y for x, y in zip(f, center)]])
        if any((difference * normals.transpose()).tolist()[0]):
            continue
        counts[1] += 1
        if sum(a * b for a, b in zip(form, f)) % modulus == residue:
            counts[2] += 1
    return counts


def main():
    rng = Random(357)
    initial, periods, sketch_work = sketch()
    assert periods == (13, 14) and initial.nrows() == 19
    cert_work, depth, precision = certify_rational_span(initial, rng)
    one_mark = max(
        ((0, 1, i) for i in range(2, N + 2)),
        key=lambda selection: prod(invariants(columns(initial, selection))),
    )
    selections = (tuple(range(initial.ncols())), tuple(range(N + 2)), one_mark)
    lattices, grades, local_work, changes = recover_modulus(initial, rng, selections)
    learned = lattices[0]
    forms = [(WEIGHTS, SCORE), (RAW, C)]
    rep, directions = integral_section(learned, forms)
    modulus, form, residue = short_congruence(rep, directions)
    assert (modulus, form, residue) == (3, [1, 1, 0, 0, 0, 0, 0, 0], 0)
    assert invariants(directions) == [1, 1, 3]
    w, b, d = data_matrices(learned, N, forms)
    _, modular_directions = modular_image(w, b, d, modulus)
    assert any(
        row[0] % modulus
        for row in (modular_directions * fmpz_mat([form]).transpose()).tolist()
    )

    actual, _, _, _, winner = exact_audit(grades)
    assert all(
        got == basis(columns(actual, tag)) for got, tag in zip(lattices, selections)
    )
    assert (winner[0] + winner[1]) % 3 == 0
    counts = audit_window(learned, modulus, form, residue)
    assert counts == [8, 6, 3]
    print(f"small-period sketch {periods}: rank 19, index 6, {sketch_work} transitions")
    print(
        f"rational kernel certificate: degree {depth} modulo 2^{precision}, {cert_work} transitions"
    )
    print(
        f"factor-free composite evaluation: {local_work} transitions, updates {changes}"
    )
    print(
        f"simultaneous bank indices: initial [6, 3, 2], final "
        f"{[prod(invariants(item)) for item in lattices]}"
    )
    print(
        f"exact integer direction invariants {invariants(directions)}, trit x0+x1=0, winner {winner}"
    )
    print(f"independent original chart audit: residue / rational / integral {counts}")


if __name__ == "__main__":
    main()
