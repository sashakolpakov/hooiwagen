"""Check affine fine-ratio updates on ramified physical residue classes."""

from itertools import product
from math import isqrt, prod
from random import Random

from congruence_dither_anchors import SplitBall, dot, energy
from dyadic_binomial_readout import DyadicRing, quadratic_pair, ratio_word, sigma
from flint import fmpq_poly, fmpz_mat


def uniformizer_order(ring, word):
    return next(j for j in range(ring.n) if ring.pi_bit(word, j))


def word_ratio(word, bits, first=5):
    n = len(word)
    if first == 5:
        pair = quadratic_pair(word)
    else:
        polynomial = fmpq_poly([1] + [0] * (n - 1) + [1])
        left = fmpq_poly(list(word)) ** 2 % polynomial
        right = (
            fmpq_poly(list(sigma(word, first)))
            * fmpq_poly(list(sigma(word, 2 - first)))
            % polynomial
        )
        pair = left, right
    result = ratio_word(pair, n, bits)
    assert result is not None
    return result


def translate(word, scale, update):
    return tuple(x + scale * y for x, y in zip(word, update))


class FineRatio:
    def __init__(self, word, coarse_bits, precision, first=5):
        n = len(word)
        self.ring = DyadicRing(n, (precision + n - 1) // n)
        self.word, self.scale, self.precision = word, 1 << coarse_bits, precision
        self.first = first
        self.order = uniformizer_order(self.ring, word)
        self.depth = n * coarse_bits - self.order
        difference = (first - 1) % (2 * n)
        step = difference & -difference
        assert (
            4 <= step <= n // 2
            and self.depth >= step
            and precision <= 2 * (self.depth + step)
        )
        self.base = word_ratio(word, self.ring.precision, self.first)
        self.columns = []
        for j in range(n):
            axis = tuple(int(i == j) for i in range(n))
            value = word_ratio(
                translate(word, self.scale, axis), self.ring.precision, self.first
            )
            self.columns.append(self.ring.subtract(value, self.base))

    def predict(self, update):
        return tuple(
            (x + dot(row, update)) % self.ring.modulus
            for x, row in zip(self.base, zip(*self.columns))
        )

    def actual(self, update):
        return word_ratio(
            translate(self.word, self.scale, update), self.ring.precision, self.first
        )

    def first_order(self, update):
        n, modulus = self.ring.n, self.ring.modulus
        polynomial = fmpq_poly([1] + [0] * (n - 1) + [1])
        _, inverse, _ = fmpq_poly(list(self.word)).xgcd(polynomial)
        divided = (self.scale * fmpq_poly(list(update)) * inverse) % polynomial
        eta = tuple(
            int(divided[j].p) * pow(int(divided[j].q), -1, modulus) % modulus
            for j in range(n)
        )
        alpha, beta = sigma(eta, self.first), sigma(eta, 2 - self.first)
        q_eta = tuple((2 * a - b - c) % modulus for a, b, c in zip(eta, alpha, beta))
        return self.ring.add(self.base, self.ring.multiply(self.base, q_eta))


def random_controls():
    rng = Random(1153)
    for n in (8, 16, 32):
        for t, step in product((0, 1, 2, n // 2 - 1), (4, n // 2)):
            coarse = 2
            precision = 2 * (n * coarse - t + step)
            ring = DyadicRing(n, (precision + n - 1) // n)
            unit = [rng.randrange(-3, 4) for _ in range(n)]
            if sum(unit) % 2 == 0:
                unit[0] += 1
            anchor = ring.multiply(unit, ring.pi_powers[t])
            chart = FineRatio(anchor, coarse, precision, first=1 + step)
            assert chart.order == t
            for _ in range(12):
                update = tuple(rng.randrange(-4, 5) for _ in range(n))
                error = ring.subtract(chart.actual(update), chart.predict(update))
                assert ring.zero_mod_pi(error, precision)
    print("random signed physical lifts through n=32 pass at precision 2s+2D")


def native_congruence_index(chart, target_ratio, precision, weights, prime):
    n = chart.ring.n
    difference = chart.ring.subtract(target_ratio, chart.base)
    rows, targets, moduli = [], [], []
    for j, row in enumerate(chart.ring.change):
        rows.append([dot(row, column[j:]) for column in chart.columns])
        targets.append(dot(row, difference[j:]))
        moduli.append(1 << max(0, (precision - j + n - 1) // n))
    rows.append([chart.scale * value for value in weights])
    targets.append(-dot(weights, chart.word))
    moduli.append(prime)
    size = len(moduli)
    slack = [
        [modulus * int(i == j) for j in range(size)] for i, modulus in enumerate(moduli)
    ]
    matrix = fmpz_mat([list(col) for col in zip(*rows)] + slack)
    hnf, change = matrix.hnf(transform=True)
    basis = fmpz_mat(hnf.tolist()[:size])
    coordinates = fmpz_mat([targets]) * basis.inv()
    assert all(value.q == 1 for value in coordinates.tolist()[0])
    representative = coordinates * fmpz_mat(change.tolist()[:size])
    lift = [int(value) for value in representative.tolist()[0][:n]]
    assert all(
        (dot(row, lift) - target) % modulus == 0
        for row, target, modulus in zip(rows, targets, moduli)
    )
    index, residual = divmod(prod(moduli), abs(int(basis.det())))
    assert residual == 0
    return index


def native_control():
    n, prime, root, minimum = 8, 337, 191, 6
    weights = tuple(pow(root, j, prime) for j in range(n))
    first_shell = sorted(
        word
        for word in SplitBall(prime, weights, minimum).fiber(0, minimum)
        if any(word)
    )
    assert first_shell and min(map(energy, first_shell)) == minimum
    target = first_shell[0]
    anchor = tuple((value + 2) % 4 - 2 for value in target)
    chart = FineRatio(anchor, 2, 2 * (2 * n - 1) + 8)
    assert chart.order == 1
    target_ratio = word_ratio(target, chart.ring.precision)
    cap = 2 * minimum + 6
    alphabet = [
        range((-isqrt(cap) - value + 3) // 4, (isqrt(cap) - value) // 4 + 1)
        for value in anchor
    ]
    coarse, fine = [], []
    first_order_failure = False
    for z in product(*alphabet):
        word = translate(anchor, 4, z)
        if energy(word) > cap:
            continue
        exact = chart.actual(z)
        assert chart.ring.zero_mod_pi(
            chart.ring.subtract(exact, chart.predict(z)), chart.precision
        )
        mismatch = chart.ring.subtract(exact, chart.first_order(z))
        if not chart.ring.zero_mod_pi(mismatch, chart.precision):
            first_order_failure = True
        diff = chart.ring.subtract(exact, target_ratio)
        if chart.ring.zero_mod_pi(diff, 3 * n):
            coarse.append(word)
        if chart.ring.zero_mod_pi(diff, chart.precision):
            fine.append(word)
    assert first_order_failure and target in fine and len(fine) < len(coarse)
    assert min(energy(w) for w in fine if dot(w, weights) % prime == 0) == minimum
    coarse_index = native_congruence_index(chart, target_ratio, 3 * n, weights, prime)
    fine_index = native_congruence_index(
        chart, target_ratio, chart.precision, weights, prime
    )
    assert fine_index > coarse_index and fine_index % coarse_index == 0
    print(
        f"native p={prime} residue_order={chart.order} basic_bound={2 * chart.depth} "
        f"affine_precision={chart.precision} cap={cap} coarse={len(coarse)} fine={len(fine)} "
        f"verified_minimum={minimum} first_order_failure={first_order_failure} "
        f"original_congruence_index={coarse_index}->{fine_index}"
    )


if __name__ == "__main__":
    random_controls()
    native_control()
