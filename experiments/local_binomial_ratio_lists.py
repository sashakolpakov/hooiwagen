"""Acquire two dyadic binomial ratios from separate physical modular probes."""

from collections import Counter, defaultdict
from math import isqrt, prod

from anti_quadratic_orbit_readout import intersection
from congruence_dither_anchors import SplitBall, ball, dot, energy, native_rows
from dyadic_binomial_readout import (
    bezout,
    coefficient_precision,
    native_minimum,
    pair_span,
    quadratic_pair,
    ratio_word,
    recover_lines,
    single_ratio,
)
from flint import fmpq, fmpq_poly, fmpz_mat
from sympy import QQ, AlgebraicNumber, I, Poly, exp, pi, symbols


def slope_tape(weights, cap, pivot, raw_modulus, ell, alpha, work):
    n = len(weights)
    powers = [[pow(alpha, j * exponent, ell) for j in range(n)] for exponent in (1, 5, -3)]
    live = {(pivot * pivot, pivot * weights[0] % raw_modulus, *([pivot % ell] * 3))}
    for j in range(1, n):
        following = set()
        u, v, w = (row[j] for row in powers)
        for grade, raw, x, y, z in live:
            limit = isqrt(cap - grade)
            for digit in range(-limit, limit + 1):
                following.add((
                    grade + digit * digit,
                    (raw + weights[j] * digit) % raw_modulus,
                    (x + u * digit) % ell,
                    (y + v * digit) % ell,
                    (z + w * digit) % ell,
                ))
                work["transitions"] += 1
        live = following
        work["peak"] = max(work["peak"], len(live))

    menus = defaultdict(set)
    for grade, raw, x, y, z in live:
        menu = menus[grade, raw]
        denominator = y * z % ell
        if denominator:
            menu.add(x * x * pow(denominator, -1, ell) % ell)
        elif x:
            menu.add(ell)
    return menus


def short_form(n, degree, places):
    conditions = []
    for ell, alpha, menu in places:
        powers = [pow(alpha, j, ell) for j in range(n)]
        for slope in sorted(menu):
            monomials = (
                [int(i == degree) for i in range(degree + 1)]
                if slope == ell
                else [pow(slope, i, ell) for i in range(degree + 1)]
            )
            conditions.append((ell, [a * b % ell for a in monomials for b in powers]))
    dim = n * (degree + 1)
    count = len(conditions)
    if not count:
        return (1,) + (0,) * (dim - 1)
    transposed = [[row[j] for _, row in conditions] for j in range(dim)]
    transposed += [[ell * int(i == j) for j in range(count)] for i, (ell, _) in enumerate(conditions)]
    hnf, transform = fmpz_mat(transposed).hnf(transform=True)
    assert not any(value for row in hnf.tolist()[count:] for value in row)
    lattice = fmpz_mat([row[:dim] for row in transform.tolist()[count:]])
    result = tuple(map(int, lattice.lll(delta=0.99, eta=0.51, gram="exact").tolist()[0]))
    assert any(result) and all(dot(result, row) % ell == 0 for ell, row in conditions)
    return result


def rational_roots(row, n):
    x, y = symbols("X Y")
    theta = AlgebraicNumber((Poly(x**n + 1, x), exp(pi * I / n)))
    field = QQ.algebraic_field(theta)
    coefficients = [field.new(list(reversed(row[i : i + n]))) for i in range(0, len(row), n)]
    polynomial = Poly.from_list(coefficients[::-1], y, domain=field)
    for factor, _ in polynomial.factor_list()[1]:
        if factor.degree() == 1:
            a, b = factor.rep.to_list()
            root = (-b / a).to_list()[::-1]
            yield fmpq_poly([fmpq(int(r.numerator), int(r.denominator)) for r in root])


def acquire(n, prime, omega, raw_moduli, auxiliary_primes, degree):
    weights = tuple((pow(omega, j, prime) + prime // 2) % prime - prime // 2 for j in range(n))
    cap = min(map(energy, native_rows(prime, weights)))
    places = []
    for ell in auxiliary_primes:
        alpha = next(x for x in range(2, ell) if pow(x, n, ell) == ell - 1)
        places += [(ell, pow(alpha, j, ell)) for j in range(1, 2 * n, 2)]

    work = Counter()
    output = {}
    precision = coefficient_precision(n, cap) + bezout(n)[2]
    for pivot in range(1, isqrt(cap) + 1):
        tapes = [
            [slope_tape(weights, cap, pivot, modulus, ell, alpha, work) for modulus in raw_moduli]
            for ell, alpha in places
        ]
        for grade in range(pivot * pivot, cap + 1):
            carry_limit = isqrt(grade * energy(weights)) // prime
            for carry in range(-carry_limit, carry_limit + 1):
                work["queries"] += 1
                keys = [(grade, carry * prime % modulus) for modulus in raw_moduli]
                if any(key not in tape for key, tape in zip(keys, tapes[0])):
                    work["empty_relaxations"] += 1
                    continue
                conditions = []
                for (ell, alpha), local in zip(places, tapes):
                    menu = set.intersection(*(tape[key] for key, tape in zip(keys, local)))
                    if len(menu) <= degree:
                        conditions.append((ell, alpha, menu))
                row = short_form(n, degree, conditions)
                work["forms"] += 1
                norm_multiple = prod(ell for ell, _, _ in conditions)
                bound_square = (degree + 1) * energy(row) * (2 * grade) ** (2 * degree)
                if norm_multiple**2 <= bound_square**n:
                    continue
                work["certified_forms"] += 1
                readings = set()
                words = set()
                for root in rational_roots(row, n):
                    reading = ratio_word((root, fmpq_poly([1])), n, precision)
                    if reading is None:
                        continue
                    readings.add(reading)
                    lines, _ = recover_lines(reading, n, cap)
                    words.update(native_minimum(lines, weights, prime, grade))
                output[pivot, grade, carry] = (conditions, row, readings, words)
    return weights, cap, output, work


def main():
    n, prime, omega = 8, 449, 35
    raw_moduli = (173, 223)
    auxiliary_primes = (17, 97, 193)
    degree = 2
    weights, cap, output, work = acquire(n, prime, omega, raw_moduli, auxiliary_primes, degree)
    assert cap == 7
    conditions, row, readings, words = output[1, 7, 0]
    assert len(conditions) == 24 and all(len(menu) == 2 for _, _, menu in conditions)
    assert energy(row) == 7114
    assert len(readings) == 2 and len(words) == 8 and {energy(x) for x in words} == {7}
    precision = coefficient_precision(n, cap) + bezout(n)[2]
    recovered = Counter(ratio_word(quadratic_pair(word), n, precision) for word in words)
    assert set(recovered) == readings and set(recovered.values()) == {4}

    truth = set(SplitBall(prime, weights, cap).fiber(0, cap)) - {(0,) * n}
    assert min(map(energy, truth)) == min(energy(word) for _, _, _, found in output.values() for word in found)
    assert words <= truth
    # This audit is separate from the modular acquisition and recovery above.
    chart = [(dot(weights, word), word) for grade, word in ball(n, cap) if grade == cap and word[0] == 1]
    masked = [[word for raw, word in chart if raw % modulus == 0] for modulus in raw_moduli]
    assert [len(window) for window in masked] == [5, 5]
    assert [sum(word in truth for word in window) for window in masked] == [4, 4]
    spans = [pair_span(window, n) for window in masked]
    common = intersection(*spans, 2 * n)
    assert list(map(len, spans)) == [12, 12] and len(common) == 12
    assert single_ratio(common, n) is None
    print(f"n={n} p={prime} omega={omega} cap={cap} native_min={min(map(energy, truth))}")
    print(f"raw moduli={raw_moduli} auxiliary primes={auxiliary_primes} work={dict(work)}")
    print(f"coarse pair ranks=12,12 common=12; slope counts=2 at all 24 places, norm row={energy(row)}")
    print(f"recovered {len(words)} original words from {len(readings)} exact dyadic ratios")


if __name__ == "__main__":
    main()
