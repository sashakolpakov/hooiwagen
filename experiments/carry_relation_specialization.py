"""Exact T- and z-saturation on a physical native carry transfer.

The n8 rounded step features were selected in the packed_sparse_locator
experiment. This replay deliberately presents its valid relations in a
singular basis, to test both specializations and the right-hand-side update.
It does not assume that a canonical acquisition would choose this basis.
"""

from collections import Counter
from math import isqrt

from flint import nmod_mat, nmod_poly
from packed_sparse_locator import Shell, center, enumerate_grade, relation


def add(left, right):
    return tuple(a + b for a, b in zip(left, right, strict=True))


def scale(scalar, row):
    return tuple(scalar * a for a in row)


def add_t(left, right):
    return tuple(add(a, b) for a, b in zip(left, right, strict=True))


def scaled_t(scalar, row):
    return tuple(scale(scalar, v) for v in row)


def divided_by_t(row):
    if any(row[0]):
        raise ArithmeticError("Nonintegral T division")
    return row[1:]


def divided_by_z(poly, p):
    if int(poly[0]):
        raise ArithmeticError("Nonintegral z division")
    return poly // nmod_poly([0, 1], p)


def specialized_rank(rows, at, p):
    return nmod_mat([[int(v(at)) for v in row] for row in rows], p).rank()


def effective_rows(roots, p):
    """Coefficient arrays in T over F_p[z]; no evaluation at a pole."""
    z = nmod_poly([0, 1], p)
    one, zero = z**0, 0 * z
    w = (one, one, zero, zero, -one)
    u = (-one, one, zero, zero, zero)
    v = (zero, zero, -one, one, zero)
    loc = nmod_poly([1], p)
    for site in roots:
        loc *= nmod_poly([-site, 1], p)
    # G4=G0+G1. The lifted u has the sparse observed support, and the
    # bit-marked copy v has support there too (literal per-word vanishing).
    zerorow = scale(zero, w)
    axis = (w,) + (zerorow,) * loc.degree()
    lift_u = tuple(scale(int(c), u) for c in loc)
    u_zv = add(u, scale(z, v))
    lift_both = tuple(scale(int(c), u_zv) for c in loc)
    initial = (
        axis,
        add_t(scaled_t(1 + z, axis), lift_u),
        add_t(scaled_t(2 - z, axis), lift_both),
    )
    assert not loc[0] and loc[1]
    assert specialized_rank([row[0] for row in initial], 1, p) == 1
    after = (
        initial[0],
        divided_by_t(add_t(initial[1], scaled_t(-1 - z, initial[0]))),
        divided_by_t(add_t(initial[2], scaled_t(z - 2, initial[0]))),
    )
    read = tuple(row[0] for row in after)
    # Rank at 1 proves generic rank 3, since there are only 3 rows.
    assert specialized_rank(read, 1, p) == 3 and specialized_rank(read, 0, p) == 2
    restored = (
        read[0],
        read[1],
        tuple(divided_by_z(b - a, p) for a, b in zip(read[1], read[2])),
    )
    assert specialized_rank(restored, 0, p) == 3
    assert restored[1] == scale(int(loc[1]), u)
    assert restored[2] == scale(int(loc[1]), v)
    return loc // nmod_poly([0, 1], p)


def transferred(shell, lifts, point, marked_bit, work):
    """At X=point evaluate the unmarked or bit-restricted Euler moments 0 and 1."""
    p = shell.p
    states = {(0, (0,) * len(shell.rows)): (1, 0)}
    for i, (h, digits) in enumerate(zip(lifts, shell.digits())):
        nxt = {}
        for digit in digits:
            if (
                marked_bit is not None
                and marked_bit[0] == i
                and not (digit >> marked_bit[1]) & 1
            ):
                continue
            offset = h * digit
            phase = pow(point, offset, p)
            for (grade, score), (amount, moment) in states.items():
                for _, key in shell.transitions(i, grade, score, (digit,)):
                    a, b = nxt.get(key, (0, 0))
                    nxt[key] = (
                        (a + amount * phase) % p,
                        (b + (moment + offset * amount) * phase) % p,
                    )
                    work["digit transitions"] += 1
        states = nxt
    sums = [0, 0]
    for (_, score), moments in states.items():
        g0, g1 = shell.marks(score)
        for j, x in enumerate(moments):
            sums[j] += (g1 - g0) * x
    work["graded transfers"] += 1
    return tuple(a % p for a in sums)


def interpolate(values, p):
    """Newton interpolation at 1,2,... over the prime field."""
    poly = nmod_poly([0], p)
    product = nmod_poly([1], p)
    for x, y in enumerate(values, 1):
        poly += ((y - int(poly(x))) * pow(int(product(x)), -1, p) % p) * product
        product *= nmod_poly([-x, 1], p)
    return poly


def acquire_rhs(shell, lifts, bits, carry_bound, quotient, work):
    p = shell.p
    assert quotient.degree() == 1 and carry_bound + 3 < p
    samples = [[] for _ in range(len(bits) + 1)]
    for x in range(1, carry_bound + 3):
        # z=X^p has the same value on F_p. Before interpolation all weighted
        # exponents in these rows are multiples of p; even the second row's
        # additional factor z fits in degree carry_bound+1.
        def contract(bit, x=x):
            m0, m1 = transferred(shell, lifts, x, bit, work)
            return (int(quotient[0]) * m0 + int(quotient[1]) * m1) % p

        unmarked = contract(None)
        samples[0].append(unmarked)
        for j, bit in enumerate(bits, 1):
            samples[j].append((unmarked + x * contract(bit)) % p)
    polys = [interpolate(values, p) for values in samples]
    # SAME operation as on coefficients: row2 <- (row2-row1)/z.
    return polys[0], [divided_by_z(f - polys[0], p) for f in polys[1:]]


def read(shell, lifts, bits, cap, base, columns):
    p = shell.p
    stats, recovered = Counter(), []
    for candidate in range(cap + 1):
        if any(any(poly[j] for j in range(candidate)) for poly in (base, *columns)):
            stats["lower RHS present"] += 1
            continue
        lead = int(base[candidate])
        if not lead:
            stats["zero unmarked readout"] += 1
            continue
        x = [0] * shell.n
        readings = [int(col[candidate]) * pow(lead, -1, p) % p for col in columns]
        if any(b not in (0, 1) for b in readings):
            stats["nonbinary"] += 1
            continue
        for (i, j), b in zip(bits, readings):
            x[i] += b << j
        if (
            any(a not in allowed for a, allowed in zip(x, shell.digits()))
            or sum(a * a for a in x) != shell.energy
            or sum(a * h for a, h in zip(x, lifts)) != p * candidate
            or sum(a * h for a, h in zip(x, shell.weights)) % p
        ):
            stats["physical verification failed"] += 1
            continue
        recovered.append((candidate, tuple(x)))
        stats["verified"] += 1
    return recovered, stats


def main():
    p, n, omega, q = 257, 8, 249, 13
    rows = tuple(
        tuple(
            center((q * center(t * pow(omega, i, p), p) + p // 2) // p, q)
            for i in range(n)
        )
        for t in (18, 22)
    )
    shell = Shell(n, p, omega, 5, rows, False)
    roots, mark, _ = relation(shell, 2)
    assert roots == [0, 194] and mark == (p - 1, 1)
    quotient = effective_rows(roots, p)
    # Written input tags. The selector's only carry input is a bound from
    # nonnegative physical digits and their energy; the winning carry is absent.
    lifts = tuple(h + p * (1 + (i + 1) ** 2 % 5) for i, h in enumerate(shell.weights))
    cap = shell.energy * max(lifts) // p
    bits = [(i, j) for i in range(n) for j in range(isqrt(shell.energy).bit_length())]
    work = Counter()
    base, packed_bits = acquire_rhs(shell, lifts, bits, cap, quotient, work)
    recovered, stats = read(shell, lifts, bits, cap, base, packed_bits)
    assert recovered == [(7, (1, 0, 0, 0, 0, 2, 0, 0))]

    # Independent physical control. Check every post-saturation RHS coefficient
    # at each carry, including all zero bits and the input's unmarked weight.
    exact = [[0] * (cap + 1) for _ in range(1 + len(bits))]
    for word in enumerate_grade(shell, shell.energy, shell.digits()):
        exponent = sum(a * h for a, h in zip(word, lifts))
        carry, residue = divmod(exponent, p)
        scores = tuple(sum(a * b for a, b in zip(word, row)) for row in shell.rows)
        g0, g1 = shell.marks(scores)
        weighted = (g1 - g0) * int(quotient(residue)) % p
        if residue:
            assert weighted == 0
        else:
            for j, b in enumerate([1] + [(word[i] >> t) & 1 for i, t in bits]):
                exact[j][carry] += b * weighted
    assert [nmod_poly(row, p) for row in exact] == [base, *packed_bits]
    print(
        "n,p,omega; locator roots; written tagged weights", (n, p, omega), roots, lifts
    )
    print(
        "T=0 initial rank, T-saturated generic rank, z=0 raw rank, z-saturated rank",
        1,
        3,
        2,
        3,
    )
    print(
        "Carry range, trials, observed unmarked RHS, verified original word",
        (0, cap),
        dict(stats),
        str(base),
        recovered,
    )
    print("Interpolation points, readout work", cap + 2, dict(work))


if __name__ == "__main__":
    main()
