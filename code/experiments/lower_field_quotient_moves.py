"""Price integral one- and two-term lower-field corrections on native input rows."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt

import numpy as np
from flint import fmpz_mat, fmpz_poly


def rotate(word, shift):
    result = np.roll(word, shift)
    result[:shift] *= -1
    return result


def norm_sq(word):
    return int(word @ word)


def canonical(word):
    return min(
        tuple(map(int, candidate))
        for shift in range(len(word))
        for candidate in (rotate(word, shift), -rotate(word, shift))
    )


def native_rows(n, p, omega, sites):
    size = len(sites)
    pivot_inverse = pow(pow(omega, sites[-1], p), -1, p)
    basis = [[0] * size for _ in range(size)]
    for row, site in enumerate(sites[:-1]):
        basis[row][row] = 1
        basis[row][-1] = -pow(omega, site, p) * pivot_inverse % p
    basis[-1][-1] = p
    reduced = fmpz_mat(basis).lll(delta=0.75, eta=0.51, gram="exact")
    result = np.zeros((size, n), dtype=np.int64)
    result[:, sites] = np.asarray(reduced.tolist(), dtype=np.int64)
    return result


def verify_empty(n, p, omega, bound):
    assert bound in (4, 5)
    # All signed-unit words partition into two disjoint pieces of sizes
    # at most two and bound-2. This also compares distinct sizes.
    digits = [pow(omega, i, p) for i in range(n)]
    buckets = defaultdict(list)
    count = 0
    for size in range(bound - 1):
        for sites in combinations(range(n), size):
            support = sum(1 << j for j in sites)
            for signs in product((1, -1), repeat=size):
                key = sum(sign * digits[j] for sign, j in zip(signs, sites)) % p
                for other in buckets[key]:
                    if (support or other) and not (support & other):
                        raise AssertionError("short signed-unit word")
                if size <= 2:
                    buckets[key].append(support)
                count += 1
    # A double digit can accompany at most one unit within these bounds.
    for digit in digits:
        assert (2 * digit) % p
        if bound == 5:
            assert all(
                (2 * digit + sign * other) % p for other in digits for sign in (-1, 1)
            )
    return count


def ldlt(gram):
    n = len(gram)
    tri = [[Fraction(i == j) for j in range(n)] for i in range(n)]
    diag = []
    for j in range(n):
        diag.append(gram[j][j] - sum(tri[j][i] ** 2 * diag[i] for i in range(j)))
        for h in range(j + 1, n):
            cross = sum(tri[h][i] * tri[j][i] * diag[i] for i in range(j))
            tri[h][j] = Fraction(gram[h][j] - cross, diag[j])
    return tri, diag


def whole_field_readout(s, g, degree, bound):
    # This finite replay uses exact LDL enumeration on the admitted coset.
    # In growing degree the fixed-rank list decoder supplies the stated cost.
    basis = np.stack([rotate(g, i * (len(g) // degree)) for i in range(degree)])
    gram = fmpz_mat((basis @ basis.T).tolist())
    target = fmpz_mat((basis @ s).reshape(-1, 1).tolist())
    center = -gram.inv() * target
    remaining = bound - norm_sq(s) - (target.transpose() * center)[0, 0]
    radius = Fraction(int(remaining.numerator), int(remaining.denominator))
    determinant = int(gram.det())
    if radius < 0 or (16 * radius) ** degree > 9**degree * determinant:
        return radius, determinant, None
    mid = [Fraction(int(a.numerator), int(a.denominator)) for a in center]
    tri, diag = ldlt([[int(x) for x in row] for row in gram.tolist()])
    u = [0] * degree
    found = []

    def scan(j, slack):
        if j < 0:
            candidate = s + np.asarray(u) @ basis
            if 0 < norm_sq(candidate) <= bound:
                found.append(tuple(map(int, candidate)))
            return
        shifted = mid[j] - sum(
            tri[i][j] * (u[i] - mid[i]) for i in range(j + 1, degree)
        )
        width = slack / diag[j]
        d = shifted.denominator
        r = isqrt(width.numerator * d * d // width.denominator)
        for value in range(
            -((r - shifted.numerator) // d), (shifted.numerator + r) // d + 1
        ):
            u[j] = value
            scan(j - 1, slack - diag[j] * (value - shifted) ** 2)

    scan(degree - 1, radius)
    return radius, determinant, found


def format_word(word):
    return tuple((j, int(x)) for j, x in enumerate(word) if x)


def run(n, p, omega, longer_only):
    print("native input", n, p, omega)
    assert pow(omega, n, p) == p - 1
    monomial_values = np.asarray([pow(omega, i, p) for i in range(n)], dtype=np.int64)
    cap_basis = native_rows(n, p, omega, list(range(n)))
    incumbent = min(map(norm_sq, cap_basis))
    cap = incumbent if longer_only else incumbent - 1
    anchors = sorted(
        (s for s in cap_basis if not longer_only or cap < norm_sq(s) <= cap + 4),
        key=norm_sq,
    )
    rotations = np.vstack([rotate(s, j) for s in anchors for j in range(n)])
    energies = (rotations * rotations).sum(axis=1)
    scalar_orbits, pair_orbits = set(), {}
    # This independent scan uses the unrestricted field, before any specific
    # multiplier has been tested. It stops on its first verified affordable word.
    field_calls, field_cosets, field_hit = 0, 0, None
    scalar_lines = 0
    scalar_best = incumbent
    pair_trials = 0
    for degree in (4, 8, 16):
        step = n // degree
        for gap in range(1, step // 2 + 1, 2):
            sites = sorted(set(range(0, n, step)) | set(range(gap, n, step)))
            for row_number, g in enumerate(native_rows(n, p, omega, sites)):
                qg = norm_sq(g)
                if longer_only and qg <= cap:
                    continue
                assert gcd(*map(int, g)) == 1
                if field_hit is None:
                    # g O_E is unchanged by Y, so use n/e rotations per anchor.
                    reduced_rotations = rotations.reshape(len(anchors), n, n)[
                        :, :step
                    ].reshape(-1, n)
                    field_basis = np.stack([rotate(g, i * step) for i in range(degree)])
                    h = fmpz_mat((field_basis @ field_basis.T).tolist())
                    det = int(h.det())
                    adj = np.asarray(
                        [[int(x * det) for x in line] for line in h.inv().tolist()],
                        dtype=object,
                    )
                    dots = np.asarray(reduced_rotations @ field_basis.T, dtype=object)
                    slack = ((dots @ adj) * dots).sum(axis=1)
                    slack += (
                        cap - (reduced_rotations * reduced_rotations).sum(axis=1)
                    ).astype(object) * det
                    for anchor, numerator in zip(reduced_rotations, slack):
                        field_cosets += 1
                        if numerator < 0 or (
                            16 * numerator
                        ) ** degree > 9**degree * det ** (degree + 1):
                            continue
                        field_calls += 1
                        rad, det_check, full_words = whole_field_readout(
                            anchor, g, degree, cap
                        )
                        assert det_check == det and full_words is not None
                        if full_words:
                            word = np.asarray(full_words[0], dtype=np.int64)
                            assert (
                                norm_sq(word) <= cap
                                and int(monomial_values @ word) % p == 0
                            )
                            field_hit = degree, gap, row_number, rad, det, word
                            break
                inner = rotations @ g
                lower = inner // qg
                scalar_lines += len(rotations)
                for m in (lower, lower + 1):
                    costs = energies - 2 * inner * m + qg * m * m
                    positive = costs[costs > 0]
                    if len(positive):
                        scalar_best = min(scalar_best, int(positive.min()))
                    if np.any(costs == 0):
                        scalar_best = min(scalar_best, qg)
                    for j in np.flatnonzero((costs > 0) & (costs <= cap)):
                        scalar_orbits.add(canonical(rotations[j] - m[j] * g))
                # If a scalar optimum has energy zero, every other multiple
                # on that line has cost at least qg > cap.
                for lag in range(1, degree // 2 + 1):
                    for sign in (-1, 1):
                        moved = g + sign * rotate(g, lag * step)
                        inner_pair = rotations @ moved
                        for orientation in (-1, 1):
                            costs = (
                                energies + norm_sq(moved) + 2 * orientation * inner_pair
                            )
                            pair_trials += len(rotations)
                            for j in np.flatnonzero((costs > 0) & (costs <= cap)):
                                f = rotations[j] + orientation * moved
                                assert int(monomial_values @ f) % p == 0
                                if canonical(f) not in pair_orbits:
                                    pair_orbits[canonical(f)] = (
                                        degree,
                                        gap,
                                        row_number,
                                        lag,
                                        sign,
                                        orientation,
                                        rotations[j].copy(),
                                        g.copy(),
                                        f.copy(),
                                    )
    assert field_hit is not None
    assert not scalar_orbits and pair_orbits
    assert all(norm_sq(item[-1]) == cap for item in pair_orbits.values())
    half_word_count = verify_empty(n, p, omega, cap - 1)
    print("incumbent", incumbent, "anchors", len(anchors), "tested cap", cap)
    print(
        "basis-and-scalar best",
        scalar_best,
        "scalar lines",
        scalar_lines,
        "scalar winning orbits",
        len(scalar_orbits),
    )
    print("two-term trials", pair_trials, "winning orbits", len(pair_orbits))
    print(
        "unrestricted field search",
        field_cosets,
        "cosets checked",
        field_calls,
        "lists priced",
    )
    print(
        "first field degree, gap, row, radius squared, Gram det, physical word",
        *field_hit[:-1],
        format_word(field_hit[-1]),
    )
    print("half words checked for emptiness through", cap - 1, half_word_count)
    modulus = fmpz_poly([1] + [0] * (n - 1) + [1])
    for degree, gap, row, lag, sign, orientation, s, g, f in pair_orbits.values():
        polynomial = fmpz_poly(list(map(int, g)))
        index = abs(int(polynomial.resultant(modulus))) // p
        assert abs(int(polynomial.resultant(modulus))) == p * index
        odd = sum(int(x) * pow(omega * omega, j, p) for j, x in enumerate(f[1::2])) % p
        even = sum(int(x) * pow(omega * omega, j, p) for j, x in enumerate(f[::2])) % p
        assert (even + omega * odd) % p == 0
        print(
            "degree, gap, row, lag, sign, orientation",
            (degree, gap, row, lag, sign, orientation),
        )
        print("q(s), q(g), q(f)", (norm_sq(s), norm_sq(g), norm_sq(f)), "index", index)
        print("s, g, f", format_word(s), format_word(g), format_word(f))
        print("even and odd child targets", (even, odd))
        radius, determinant, full_words = whole_field_readout(s, g, degree, cap)
        if full_words is not None:
            assert tuple(map(int, f)) in full_words
        print(
            "whole field radius squared, Gram determinant, exact count",
            radius,
            determinant,
            len(full_words) if full_words is not None else "outside certificate",
        )


if __name__ == "__main__":
    run(64, 110849, 1416, longer_only=True)
    run(32, 1390913, 624588, longer_only=False)
