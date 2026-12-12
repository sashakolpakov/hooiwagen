"""Verify a collective energy ceiling from five native guide subgroups."""

from fractions import Fraction
from math import prod

from congruence_dither_anchors import SplitBall, dot, energy, native_rows, nearest
from flint import fmpz_mat


def rotate(word, steps):
    for _ in range(steps):
        word = (-word[-1], *word[:-1])
    return word


def orthogonalize(rows):
    basis = []
    norms = []
    for row in rows:
        v = tuple(map(Fraction, row))
        for b, qb in zip(basis, norms):
            a = dot(row, b) / qb
            v = tuple(x - a * y for x, y in zip(v, b))
        basis.append(v)
        norms.append(energy(v))
        assert norms[-1] > 0
    return basis, norms


def projector(basis, norms):
    n = len(basis[0])
    return [
        [
            Fraction(i == j) - sum(b[i] * b[j] / q for b, q in zip(basis, norms))
            for j in range(n)
        ]
        for i in range(n)
    ]


def positive_definite(matrix):
    m = [row[:] for row in matrix]
    for i in range(len(m)):
        pivot = m[i][i]
        if pivot <= 0:
            return False
        for j in range(i + 1, len(m)):
            for k in range(i + 1, len(m)):
                m[j][k] -= m[j][i] * m[i][k] / pivot
    return True


def in_integer_span(word, rows, basis, norms):
    v = word
    for row, b, qb in zip(reversed(rows), reversed(basis), reversed(norms)):
        a = dot(v, b) / qb
        if a.denominator != 1:
            return False
        v = tuple(x - a * y for x, y in zip(v, row))
    return not any(v)


def in_modular_span(word, rows, modulus):
    m = [[a % modulus for a in row] for row in (*rows, word)]
    last = len(rows)
    for r in range(last):
        j = next(j for j, a in enumerate(m[r]) if a)
        inv = pow(m[r][j], -1, modulus)
        for i in range(r + 1, last + 1):
            factor = m[i][j] * inv % modulus
            m[i] = [(a - factor * b) % modulus for a, b in zip(m[i], m[r])]
    return not any(m[-1])


def ceiling_control():
    n, p, omega = 8, 3217, 279
    powers = tuple(pow(omega, i, p) for i in range(n))
    assert pow(omega, n, p) == p - 1
    reduced = native_rows(p, powers)
    incumbent = min(map(energy, reduced))
    assert incumbent == 11
    rows = [row for row in reduced if energy(row) > incumbent]
    assert list(map(energy, rows)) == [12, 14, 13, 14, 15]
    panels = (
        (2, 3, (0, 1, 3)),
        (3, 7, (1, 4, 2)),
        (5, 5, (2, 3, 1, 0)),
        (7, 4, (0, 3, 1, 4)),
        (11, 7, (3, 0, 1, 4)),
    )

    weight = 0
    expense = Fraction(0)
    matrices = []
    modules = []
    match_volume = 1
    quotient_index = 1
    for d, shift, sites in panels:
        guide = [rotate(rows[i], shift) for i in sites]
        basis, norms = orthogonalize(guide)
        radius2 = sum(norms) / 4
        matrices.append(projector(basis, norms))
        modules.append((d, guide, basis, norms))
        match_volume *= d ** len(sites)
        quotient_index *= d ** (n - len(sites))
        assert 0 < d * d * (incumbent - radius2) < incumbent
        assert d * d * radius2 / (d * d - 1) > incumbent
        weight += d * d
        expense += d * d * radius2

    assert prod(d for d, _, _ in panels) == 2310
    m = 4
    slack = [
        [
            Fraction(m * (i == j)) - sum(matrix[i][j] for matrix in matrices)
            for j in range(n)
        ]
        for i in range(n)
    ]
    assert positive_definite(slack)
    ceiling = expense / (weight - m)
    assert 10 < ceiling < incumbent

    original = set(SplitBall(p, powers, incumbent).fiber(0, incumbent)) - {(0,) * n}
    assert len(original) == 16 and {energy(f) for f in original} == {11}
    match_sets = []
    exception_sets = []
    for d, guide, basis, norms in modules:
        match_sets.append({f for f in original if in_modular_span(f, guide, d)})
        exception_sets.append(
            {f for f in original if in_integer_span(f, guide, basis, norms)}
        )
    assert list(map(len, match_sets)) == [0, 0, 2, 0, 0]
    assert list(map(len, exception_sets)) == [0, 0, 2, 0, 0]
    assert not set.intersection(*match_sets)
    assert not any(
        all(in_modular_span(f, g, d) for d, g, _, _ in modules)
        for words in exception_sets
        for f in words
    )
    print(f"original minimum {incumbent}, {len(original)} original shortest words")
    print(f"joint guide-image size {match_volume}, native chart index {quotient_index}")
    print(f"each individual energy ceiling exceeds {incumbent}")
    print(f"joint ceiling {float(ceiling):.8f}, integer ceiling {int(ceiling)}")
    print(
        f"light exact-span exceptions {list(map(len, exception_sets))}; none pass all moduli"
    )


def tangent_control():
    n, p, omega = 16, 577, 400
    powers = tuple(pow(omega, i, p) for i in range(n))
    b = native_rows(p, powers)[1]
    guide = tuple(2 * x - y for x, y in zip(rotate(b, 28), b))
    assert energy(b) == 4 and energy(guide) == 12
    actual = set(SplitBall(p, powers, 4).fiber(0, 4)) - {(0,) * n}
    assert len(actual) == 96 and {energy(f) for f in actual} == {4}
    matches = {f for f in actual if in_modular_span(f, [guide], 2)}
    assert len(matches) == 2
    for f in matches:
        c = next(
            c for c in (0, 1) if all((a - c * b) % 2 == 0 for a, b in zip(f, guide))
        )
        h = tuple((a - c * b) // 2 for a, b in zip(f, guide))
        reading = Fraction(2 * dot(h, guide), energy(guide))
        assert dot(f, guide) == 0 and reading.denominator == 1 and reading.numerator % 2
        assert dot(powers, h) % p == 0
    print(
        f"tangent first shell: {len(matches)} matches all obey both the rational cut and odd reading"
    )


def divided_moves(rows, moduli):
    n = len(rows)
    cap = min(map(energy, rows))
    current = [f for f in rows if energy(f) == cap]
    best = None
    attempts = 0
    for j in range(n):
        guides = [rotate(g, j) for g in rows]
        inverse = fmpz_mat(guides).inv().tolist()
        for f in current:
            coeffs = [dot(f, col) for col in zip(*inverse)]
            assert all(z.denominator == 1 for z in coeffs)
            coeffs = list(map(int, coeffs))
            for d in moduli:
                attempts += 1
                active = [g for z, g in zip(coeffs, guides) if z % d]
                divisible = [
                    (z // d, g) for z, g in zip(coeffs, guides) if z and z % d == 0
                ]
                if not divisible:
                    continue
                residual = tuple(sum(z * g[i] for z, g in divisible) for i in range(n))
                stars, norms = orthogonalize(active)
                for g, star, norm in zip(
                    reversed(active), reversed(stars), reversed(norms)
                ):
                    t = nearest(dot(residual, star) / norm)
                    residual = tuple(x - t * y for x, y in zip(residual, g))
                grade = energy(residual)
                assert grade > 0
                if grade < cap:
                    cap = grade
                    best = (residual, j, d, len(active))
    return cap, best, attempts


def move_control(p, omega, expected_cap, expected_minimum):
    n = 16
    powers = tuple(pow(omega, i, p) for i in range(n))
    rows = native_rows(p, powers)
    incumbent = min(map(energy, rows))
    assert incumbent == expected_cap
    best, witness, attempts = divided_moves(rows, (2, 3, 5, 7))
    assert witness and best == expected_minimum
    word, rotation, modulus, rank = witness
    exact = set(SplitBall(p, powers, best).fiber(0, best)) - {(0,) * n}
    assert word in exact and {energy(f) for f in exact} == {best}
    print(
        f"p={p}: {incumbent} -> {best} in {attempts} moves; "
        f"witness rotation {rotation}, modulus {modulus}, active rank {rank}"
    )


def main():
    ceiling_control()
    tangent_control()
    move_control(99713, 43978, 10, 8)
    move_control(47809, 21588, 9, 8)


if __name__ == "__main__":
    main()
