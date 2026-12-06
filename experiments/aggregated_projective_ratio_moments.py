"""Round six root-only half-ball moments and recover three native orbits."""

from collections import Counter
from itertools import combinations, product
from math import isqrt

from exact_grade_projective_moments import (
    coefficients,
    conjugate,
    exact_solve,
    field_polynomial_roots,
    mark_from_ratio,
)
from flint import arb, ctx, fmpq_poly
from native_pair_orbit_alias import complete_small_shell, decode_mark


def light_histogram(n, prime, root, cap):
    table = Counter({(0, 0): 1})
    for j in range(n):
        nxt = Counter()
        w = pow(root, j, prime)
        for (grade, residue), count in table.items():
            limit = isqrt(cap - grade)
            for digit in range(-limit, limit + 1):
                nxt[grade + digit**2, (residue + w * digit) % prime] += count
        table = nxt
    return tuple(sum(table[e, a] for e in range(cap + 1)) for a in range(prime))


def integrated_response(histogram, n, prime, root):
    total = sum(histogram)
    cosines = [(2 * arb.pi() * j / prime).cos() for j in range(prime)]
    powers = [pow(root, j, prime) for j in range(2 * n)]
    assert all(histogram[a] == histogram[a * root % prime] for a in range(prime))
    response = [None] * prime
    for s in range(prime):
        if response[s] is None:
            value = sum(histogram[a] * cosines[s * a % prime] for a in range(prime))
            for power in powers:
                response[s * power % prime] = value / total
    return response


def marked_grade_four(n, prime, root, size, cyclotomic):
    moments = [[fmpq_poly() for _ in range(prime)] for _ in range(2 * size + 1)]
    monomials = [fmpq_poly([0] * j + [1]) for j in range(n)]
    powers = [pow(root, j, prime) for j in range(n)]
    odd_degree = 2 * size - 1

    def insert(sites, values):
        f = sum(d * monomials[j] for d, j in zip(values, sites))
        residue = sum(d * powers[j] for d, j in zip(values, sites)) % prime
        a = f * f % cyclotomic
        bar = conjugate(f, -1, n)
        b = conjugate(f, 3, n) * bar % cyclotomic
        a_powers, b_powers = [fmpq_poly([1])], [fmpq_poly([1])]
        for _ in range(odd_degree):
            a_powers.append(a_powers[-1] * a % cyclotomic)
            b_powers.append(b_powers[-1] * b % cyclotomic)
        for j in range(2 * size):
            value = values[0] ** 2 * a_powers[odd_degree - j] * b_powers[j]
            moments[j][residue] += value % cyclotomic
        positive = values[0] ** 2 * (f * bar % cyclotomic) ** odd_degree % cyclotomic
        moments[-1][residue] += fmpq_poly([positive[0]])

    # The pivot at site zero kills every other word on this grade.
    insert((0,), (2,))
    insert((0,), (-2,))
    for sites_after_pivot in combinations(range(1, n), 3):
        for values in product((-1, 1), repeat=4):
            insert((0, *sites_after_pivot), values)
    return moments


def recurrence(moments, cyclotomic):
    n = cyclotomic.degree()
    for d in range(1, len(moments) // 2 + 1):
        columns = []
        for j in range(d):
            for shift in range(n):
                unit = fmpq_poly([0] * shift + [1])
                column = tuple(
                    c
                    for past in moments[j : j + len(moments) - d]
                    for c in coefficients(past * unit % cyclotomic, n)
                )
                columns.append(column)
        target = tuple(-value for m in moments[d:] for value in coefficients(m, n))
        solution = exact_solve(columns, target)
        if solution is not None:
            return [
                fmpq_poly(list(solution[j : j + n])) for j in range(0, d * n, n)
            ] + [fmpq_poly([1])]
    return None


def rounded_values(marked, response, slopes, n, prime):
    filter_weights = [arb(1)] * prime
    maximum_error = []
    for t in slopes:
        filter_weights = [
            w * response[t * s % prime] ** 2 for s, w in enumerate(filter_weights)
        ]
        errors = [
            sum(abs(int(poly[j])) * w for poly, w in zip(row[1:], filter_weights[1:]))
            for row in marked
            for j in range(n)
        ]
        maximum_error.append(max(float(x.upper()) for x in errors))
        if all(x < arb("0.125") for x in errors):
            break
    assert maximum_error[-1] < 0.125
    approximate = [
        [
            sum(arb(int(poly[j])) * w for poly, w in zip(row, filter_weights))
            for j in range(n)
        ]
        for row in marked
    ]
    rounded = [
        fmpq_poly([(v + arb("0.5")).floor().unique_fmpz() for v in row])
        for row in approximate
    ]
    assert all(
        abs(approximate[i][j] - int(poly[j])) < arb("0.125")
        for i, poly in enumerate(rounded)
        for j in range(n)
    )
    assert tuple(rounded) == tuple(row[0] for row in marked)
    return rounded, maximum_error


def main():
    n, prime, root, grade, size = 16, 641, 160, 4, 3
    ctx.prec = 128
    cyclotomic = fmpq_poly([1] + [0] * (n - 1) + [1])
    hist = light_histogram(n, prime, root, grade // 2)
    response = integrated_response(hist, n, prime, root)
    marked = marked_grade_four(n, prime, root, size, cyclotomic)
    moments, errors = rounded_values(marked, response, range(1, 10), n, prime)
    polynomial = recurrence(moments[:-1], cyclotomic)
    assert polynomial is not None and len(polynomial) == 4
    ratios, precision = field_polynomial_roots(polynomial, grade, cyclotomic)
    recovered = set()
    for ratio in ratios:
        mark = mark_from_ratio(ratio, grade, cyclotomic)
        recovered.update(decode_mark(mark, grade, prime, root)[0])
    positive = 0
    for word in recovered:
        f = fmpq_poly(list(word))
        norm = f * conjugate(f, -1, n) % cyclotomic
        positive += word[0] ** 2 * (norm ** (2 * size - 1) % cyclotomic)[0]
    assert positive == moments[-1][0]
    audited, _ = complete_small_shell(n, prime, root)
    assert recovered == set(audited)
    print(f"light records {sum(hist)}; moment coefficient error per bank {errors}")
    print(f"six field sums; Prony degree {len(polynomial) - 1}; auxiliary {precision}")
    print(f"positive trace {positive}, accounted for by the decoded orbits")
    print(
        f"recovered {len(recovered)} native orientations, verified against physical audit"
    )


if __name__ == "__main__":
    main()
