"""Lift a native Gaussian line from one dyadic binomial measurement."""

from collections import Counter
from itertools import product
from math import comb, isqrt, lcm

from anti_quadratic_orbit_readout import (
    RowBasis,
    intersection,
    plane_minimum,
    rotate,
    transfer,
)
from congruence_dither_anchors import SplitBall, dot, energy, native_rows
from flint import fmpq_poly, fmpz_mat, fmpz_poly


def sigma(word, exponent):
    n = len(word)
    result = [0] * n
    for i, digit in enumerate(word):
        wrap, j = divmod(exponent * i, n)
        result[j] = (-1 if wrap % 2 else 1) * digit
    return tuple(result)


def bezout(n):
    m = n // 2
    b = next(j for j in range(m) if pow(5, j, 2 * n) == 2 * n - 3)
    period = fmpq_poly([1] * m)
    factor = fmpq_poly([2] + [1] * (b - 1))
    gcd, inverse, _ = factor.xgcd(period)
    assert gcd == 1
    coefficients = [-value for value in inverse.coeffs()]
    denominator = lcm(*(int(value.q) for value in coefficients))
    integral = [int(value * denominator) for value in coefficients]
    x_minus_one = fmpq_poly([-1, 1])
    assert (fmpq_poly(integral) * factor + denominator) % period == 0
    assert (fmpq_poly(integral) * (-x_minus_one) * factor - denominator * x_minus_one) % (
        period * x_minus_one
    ) == 0
    v = (denominator & -denominator).bit_length() - 1
    assert v <= m.bit_length() - 1
    return denominator, integral, v


class DyadicRing:
    def __init__(self, n, precision):
        self.n = n
        self.precision = precision
        self.modulus = 1 << precision
        self.one = (1,) + (0,) * (n - 1)
        self.pi_powers = [self.one]
        for _ in range(n * precision):
            last = self.pi_powers[-1]
            self.pi_powers.append(self.add(last, rotate(last)))
        self.change = [
            [(-1) ** (k - j) * comb(k, j) for k in range(j, n)] for j in range(n)
        ]

    def add(self, a, b):
        return tuple((x + y) % self.modulus for x, y in zip(a, b))

    def subtract(self, a, b):
        return tuple((x - y) % self.modulus for x, y in zip(a, b))

    def multiply(self, a, b):
        c = fmpz_poly(list(a)) * fmpz_poly(list(b))
        return tuple(int(c[i] - c[i + self.n]) % self.modulus for i in range(self.n))

    def power(self, a, exponent):
        period = 1 << (self.precision + self.n.bit_length() - 1)
        exponent %= period
        result = self.one
        while exponent:
            if exponent & 1:
                result = self.multiply(result, a)
            a = self.multiply(a, a)
            exponent //= 2
        return result

    def pi_bit(self, coefficients, place):
        k, j = divmod(place, self.n)
        return (dot(self.change[j], coefficients[j:]) >> k) & 1

    def zero_mod_pi(self, coefficients, precision):
        for j, row in enumerate(self.change):
            bits = max(0, (precision - j + self.n - 1) // self.n)
            if dot(row, coefficients[j:]) % (1 << bits):
                return False
        return True

    def square_roots(self, square, precision):
        assert precision > 2 * self.n + 1
        for ambiguous_bit in (0, 1):
            answer = self.one
            for k in range(1, precision - self.n):
                if k == self.n:
                    bit = ambiguous_bit
                else:
                    error = self.subtract(square, self.multiply(answer, answer))
                    place = min(2 * k, self.n + k)
                    bit = self.pi_bit(error, place)
                if bit:
                    answer = self.add(answer, self.pi_powers[k])
            if self.zero_mod_pi(self.subtract(self.multiply(answer, answer), square), precision):
                yield answer


def coefficient_precision(n, cap):
    witness_squared = (1 << (n + 1)) * n * cap * cap
    return (witness_squared.bit_length() + 1) // 2


def quotient_residues(reading, n, final):
    denominator, exponents, v = bezout(n)
    ring = DyadicRing(n, final + v)
    assert ring.pi_bit(reading, 0)
    product_value = ring.one
    conjugate = reading
    for coefficient in exponents:
        product_value = ring.multiply(product_value, ring.power(conjugate, coefficient))
        conjugate = sigma(conjugate, 5)
    exponent_modulus = 1 << (ring.precision + n.bit_length() - 1)
    inverse_odd = pow(denominator >> v, -1, exponent_modulus)
    roots = {ring.power(product_value, inverse_odd)}
    for i in range(v):
        roots = {
            new for root in roots for new in ring.square_roots(root, n * (ring.precision - i))
        }
    return sorted(roots), (final, ring.precision, denominator, len(roots))


def recover_lines(reading, n, cap):
    final = coefficient_precision(n, cap)
    roots, stats = quotient_residues(reading, n, final)
    modulus = 1 << final
    ring = DyadicRing(n, final)
    lines = []
    for ratio in roots:
        rows = []
        for j in range(n):
            unit = tuple(int(i == j) for i in range(n))
            error = ring.subtract(sigma(unit, 5), ring.multiply(ratio, unit))
            rows.append([value % modulus for value in error])
        rows.extend([[modulus * int(i == j) for i in range(n)] for j in range(n)])
        hnf, change = fmpz_mat(rows).hnf(transform=True)
        assert all(not value for row in hnf.tolist()[n:] for value in row)
        kernel = fmpz_mat([row[:n] for row in change.tolist()[n:]])
        shortest = tuple(map(int, kernel.lll(delta=0.99, eta=0.51, gram="exact").tolist()[0]))
        if 0 < energy(shortest) <= (1 << (n - 1)) * cap:
            lines.append(shortest)
    return lines, stats


def quadratic_pair(word):
    n = len(word)
    ring_polynomial = fmpq_poly([1] + [0] * (n - 1) + [1])
    a = (fmpq_poly(list(word)) ** 2) % ring_polynomial
    b = (fmpq_poly(list(sigma(word, 5))) * fmpq_poly(list(sigma(word, -3)))) % ring_polynomial
    return a, b


def ratio_word(pair, n, precision):
    a, b = pair
    ring_polynomial = fmpq_poly([1] + [0] * (n - 1) + [1])
    gcd, inverse, _ = b.xgcd(ring_polynomial)
    assert gcd == 1
    result = (a * inverse) % ring_polynomial
    modulus = 1 << precision
    if any(int(result[i].q) % 2 == 0 for i in range(n)):
        return None
    word = tuple(int(result[i].p) * pow(int(result[i].q), -1, modulus) % modulus for i in range(n))
    return word if sum(word) % 2 else None


def native_minimum(lines, weights, prime, cap):
    candidates = []
    n = len(weights)
    for row in lines:
        turned = tuple(-value for value in row[n // 2:]) + row[:n // 2]
        word = plane_minimum((row, turned), weights, prime)
        assert dot(word, weights) % prime == 0
        if energy(word) <= cap:
            candidates.append(word)
    return candidates


def square_control():
    n, precision = 4, 4
    ring = DyadicRing(n, precision)
    for signs in product(range(2), repeat=6):
        value = ring.one
        for k, bit in enumerate(signs, 1):
            if bit:
                value = ring.add(value, ring.pi_powers[k])
        square = ring.multiply(value, value)
        roots = list(ring.square_roots(square, n * precision))
        assert len(roots) == 2
        assert any(ring.zero_mod_pi(ring.subtract(root, value), n * (precision - 1)) for root in roots)


def seeded_control(n, prime, omega, cap):
    assert pow(omega, n, prime) == prime - 1
    weights = [pow(omega, j, prime) for j in range(n)]
    ball = SplitBall(prime, weights, cap)
    shell = {x for x in ball.fiber(0, cap) if any(x)}
    target = min(shell, key=lambda x: (energy(x), x))
    precision = coefficient_precision(n, cap) + bezout(n)[2]
    reading = ratio_word(quadratic_pair(target), n, precision)
    assert reading is not None
    lines, stats = recover_lines(reading, n, cap)
    output = native_minimum(lines, weights, prime, cap)
    assert output and min(map(energy, output)) == energy(target)
    print(f"seeded n={n} p={prime} cap={cap} min={energy(target)} precision, input, L, roots={stats}")


def pair_span(words, n):
    rows = RowBasis()
    for word in words:
        a, b = quadratic_pair(word)
        left, right = (tuple(poly[j] for j in range(n)) for poly in (a, b))
        for _ in range(n // 2):
            rows.add(left + right)
            left, right = rotate(rotate(left)), rotate(rotate(right))
    return list(rows.rows.values())


def single_ratio(rows, n):
    polynomial = fmpq_poly([1] + [0] * (n - 1) + [1])
    pairs = [(fmpq_poly(row[:n]), fmpq_poly(row[n:])) for row in rows]
    for a, b in pairs:
        if not b:
            continue
        if a and all((a * second - b * first) % polynomial == 0 for first, second in pairs):
            return a, b
        return None
    return None


def coarse_control():
    n, prime, omega = 8, 353, 36
    moduli = (233, 251)
    assert pow(omega, n, prime) == prime - 1
    weights = [(pow(omega, j, prime) + prime // 2) % prime - prime // 2 for j in range(n)]
    cap = min(map(energy, native_rows(prime, weights)))
    carry_cap = isqrt(cap * energy(weights)) // prime
    precision = coefficient_precision(n, cap) + bezout(n)[2]
    work = Counter()
    tapes = [transfer(weights, cap, modulus, work) for modulus in moduli]
    candidates = []
    for grade in range(1, cap + 1):
        for carry in range(-carry_cap, carry_cap + 1):
            states = [(grade, carry * prime % modulus) for modulus in moduli]
            if any(state not in live for state, (live, _) in zip(states, tapes)):
                continue
            coarse = [pair_span(live[state].words, n) for state, (live, _) in zip(states, tapes)]
            if min(map(len, coarse)) <= n // 2:
                continue
            common = intersection(*coarse, 2 * n)
            pair = single_ratio(common, n)
            if pair is None:
                continue
            reading = ratio_word(pair, n, precision)
            if reading is None:
                continue
            lines, stats = recover_lines(reading, n, cap)
            for word in native_minimum(lines, weights, prime, grade):
                counts = tuple(counts[state] for state, (_, counts) in zip(states, tapes))
                candidates.append((energy(word), carry, tuple(map(len, coarse)), len(common), counts, stats))
    truth = SplitBall(prime, weights, cap)
    found = min(candidates)
    assert found[:5] == (6, 0, (8, 8), 4, (6, 6))
    assert found[0] == min(energy(word) for word in truth.fiber(0, cap) if any(word))
    print(f"coarse n={n} p={prime} moduli={moduli} LLL_cap={cap} result={found} work={dict(work)}")
    reject_work = Counter()
    live, counts = transfer(weights, 2, 41, reject_work)
    pair = single_ratio(pair_span(live[2, 0].words, n), n)
    assert pair is not None and ratio_word(pair, n, 3) == (1,) + (0,) * (n - 1)
    assert counts[2, 0] == 1 and not any(any(word) for word in truth.fiber(0, 2))
    print(f"excluded grade=2 raw_target=0 auxiliary=41 records={counts[2, 0]} work={dict(reject_work)}")


if __name__ == "__main__":
    square_control()
    seeded_control(8, 337, 191, 6)
    seeded_control(16, 1153, 194, 4)
    seeded_control(32, 5953, 2840, 4)
    coarse_control()
