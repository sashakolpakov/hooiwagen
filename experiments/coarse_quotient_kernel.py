"""Check the exact finite kernel of a coarse Galois quotient."""

from collections import Counter
from itertools import product
from math import comb, isqrt, prod

from anti_quadratic_orbit_readout import intersection, rotate, transfer
from congruence_dither_anchors import SplitBall, ball, dot, energy, native_rows
from dyadic_binomial_readout import (
    DyadicRing,
    bezout,
    pair_span,
    quadratic_pair,
    quotient_residues,
    ratio_word,
    sigma,
    single_ratio,
)
from dyadic_ratio_log_join import log_quotient
from flint import fmpz_mat


def kernel_quotient(quotient, precision):
    n = len(quotient)
    ring = DyadicRing(n, precision)
    modulus = ring.modulus
    images = []
    for j in range(n):
        unit = tuple(int(i == j) for i in range(n))
        images.append(ring.subtract(sigma(unit, 5), ring.multiply(quotient, unit)))
    images.extend(tuple(modulus * int(i == j) for i in range(n)) for j in range(n))
    hnf, transform = fmpz_mat(images).hnf(transform=True)
    assert all(not value for row in hnf.tolist()[n:] for value in row)
    basis = fmpz_mat([row[:n] for row in transform.tolist()[n:]])

    # The second HNF expresses qR as a sublattice in kernel coordinates.
    inclusion = modulus * basis.inv()
    assert all(entry.q == 1 for row in inclusion.tolist() for entry in row)
    upper = fmpz_mat([[int(entry) for entry in row] for row in inclusion.tolist()]).hnf()
    diagonal = tuple(int(upper[j, j]) for j in range(n))
    assert all(x > 0 for x in diagonal)
    assert modulus**n == prod(diagonal) * abs(basis.det())
    return basis.tolist(), diagonal


def centered_residues(basis, diagonal, modulus):
    moving = [(row, count) for row, count in zip(basis, diagonal) if count > 1]
    for digits in product(*(range(count) for _, count in moving)):
        word = [0] * len(basis)
        for digit, (row, _) in zip(digits, moving):
            for j, value in enumerate(row):
                word[j] += digit * int(value)
        yield tuple((value + modulus // 2) % modulus - modulus // 2 for value in word)


def precision_through(cap):
    return max(2, (2 * isqrt(cap)).bit_length())


def unit_division(word, precision):
    ring = DyadicRing(len(word), precision)
    order = next(j for j in range(len(word)) if ring.pi_bit(word, j))
    n = len(word)
    # Use the integral multiplier here, before reducing any coefficient.
    columns = []
    actual = tuple(comb(order, j) if j <= order else 0 for j in range(n))
    for _ in range(n):
        columns.append(actual)
        actual = rotate(actual)
    matrix = fmpz_mat(columns).transpose()
    divided = matrix.inv() * fmpz_mat([word]).transpose()
    assert all(divided[j, 0].q == 1 for j in range(n))
    unit = tuple(int(divided[j, 0]) % ring.modulus for j in range(n))
    twists = matrix.inv() * fmpz_mat([sigma(columns[0], 5)]).transpose()
    assert all(twists[j, 0].q == 1 for j in range(n))
    twist = tuple(int(twists[j, 0]) % ring.modulus for j in range(n))
    quotient = ring.multiply(twist, ring.multiply(sigma(unit, 5), ring.power(unit, -1)))
    return order, quotient


def exact_count_controls():
    for n in (8, 16):
        for t in range(n // 2):
            f = tuple(comb(t, i) if i <= t else 0 for i in range(n))
            order, quotient = unit_division(f, 2)
            _, diagonal = kernel_quotient(quotient, 2)
            assert t == order
            assert prod(diagonal) == 16 * (n // 2) ** 2 // (1 + (t > 0))
    print("checked every ramified order below n/2 in degrees 8 and 16")


def original_words(quotients, precision, weights, prime, cap):
    n = len(weights)
    modulus = 1 << precision
    residual_cap = 0 if modulus > 2 * isqrt(cap) else 4 * cap // modulus**2
    shifts = [word for _, word in ball(n, residual_cap)]
    words = set()
    counts = []
    for quotient in quotients:
        basis, diagonal = kernel_quotient(quotient, precision)
        count = prod(diagonal)
        counts.append(count)
        if count > (modulus * (n // 2)) ** 2:
            continue
        for residue in centered_residues(basis, diagonal, modulus):
            if energy(residue) > cap:
                continue
            for shift in shifts:
                word = tuple(x + modulus * y for x, y in zip(residue, shift))
                if 0 < energy(word) <= cap and dot(weights, word) % prime == 0:
                    words.add(word)
    return words, counts


def supplied_ratio_control(n, prime, omega, cap):
    assert pow(omega, n, prime) == prime - 1
    weights = [pow(omega, j, prime) for j in range(n)]
    ball = SplitBall(prime, weights, cap)
    physical = min((word for word in ball.fiber(0, cap) if any(word)), key=energy)
    precision = precision_through(cap)
    order, quotient = unit_division(physical, precision)
    basis, diagonal = kernel_quotient(quotient, precision)
    assert prod(diagonal) == ((1 << precision) * (n // 2)) ** 2 // (1 + (order > 0))
    assert physical in set(centered_residues(basis, diagonal, 1 << precision))
    reading = ratio_word(quadratic_pair(physical), n, precision + bezout(n)[2])
    assert reading is not None
    quotients, stats = quotient_residues(reading, n, precision)
    words, counts = original_words(quotients, precision, weights, prime, cap)
    assert physical in words and min(map(energy, words)) == energy(physical)
    log_reading = ratio_word(quadratic_pair(physical), n, precision + 1)
    assert log_reading is not None
    log_words, log_counts = original_words(
        [log_quotient(log_reading, n, precision + 1)], precision, weights, prime, cap
    )
    assert log_counts == [prod(diagonal)] and min(map(energy, log_words)) == energy(physical)
    print(
        f"n={n} p={prime} cap={cap} ramified_order={order} powering_stats={stats} "
        f"powering_counts={counts} log_bits={precision + 1} log_counts={log_counts} "
        f"log_native={len(log_words)}"
    )


def input_window_control(precision):
    n, prime, omega = 8, 353, 36
    weights = [(pow(omega, j, prime) + prime // 2) % prime - prime // 2 for j in range(n)]
    cap = min(map(energy, native_rows(prime, weights)))
    input_bits = precision + 1
    carry_cap = isqrt(cap * energy(weights)) // prime
    moduli = (233, 251)
    work = Counter()
    tapes = [transfer(weights, cap, modulus, work) for modulus in moduli]
    candidates = []
    for grade in range(1, cap + 1):
        for carry in range(-carry_cap, carry_cap + 1):
            states = [(grade, carry * prime % modulus) for modulus in moduli]
            if any(state not in tape for state, (tape, _) in zip(states, tapes)):
                continue
            spaces = [pair_span(tape[state].words, n) for state, (tape, _) in zip(states, tapes)]
            if min(map(len, spaces)) <= n // 2:
                continue
            pair = single_ratio(intersection(*spaces, 2 * n), n)
            reading = ratio_word(pair, n, input_bits) if pair else None
            if reading is None:
                continue
            try:
                quotient = log_quotient(reading, n, input_bits)
            except ValueError:
                continue
            words, counts = original_words([quotient], precision, weights, prime, grade)
            if words:
                candidates.append((min(map(energy, words)), carry, input_bits, counts))
    expected = min(energy(w) for w in SplitBall(prime, weights, cap).fiber(0, cap) if any(w))
    result = min(candidates)
    assert result[:2] == (expected, 0)
    print(f"unchanged input windows p={prime} moduli={moduli} cap={cap} result={result} work={dict(work)}")


if __name__ == "__main__":
    exact_count_controls()
    supplied_ratio_control(8, 337, 191, 6)
    supplied_ratio_control(8, 881, 767, 7)
    supplied_ratio_control(16, 1153, 194, 4)
    supplied_ratio_control(32, 5953, 2840, 4)
    input_window_control(3)
    input_window_control(2)
