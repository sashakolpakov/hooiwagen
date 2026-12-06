"""Exact kernel sizes for single subfield quotients and mixed precisions."""

from collections import defaultdict
from itertools import product
from math import isqrt, prod
from random import Random

from coarse_quotient_kernel import centered_residues
from congruence_dither_anchors import SplitBall, dot, energy
from dyadic_binomial_readout import DyadicRing, ratio_word, sigma
from flint import fmpq_poly, fmpz_mat


class Components:
    def __init__(self, count):
        self.parent = list(range(count))

    def root(self, j):
        while self.parent[j] != j:
            self.parent[j] = self.parent[self.parent[j]]
            j = self.parent[j]
        return j

    def join(self, a, b):
        a, b = self.root(a), self.root(b)
        if a == b:
            return False
        self.parent[b] = a
        return True


def mixed_count(n, depths):
    """Count the reference kernel after untwisting by a common unit."""
    m = n // 2
    edges = []
    for exponent, bits in depths:
        power = pow(5, exponent, 2 * n)
        for u in range(m):
            unit, v = divmod(power * u, m)
            edges.append((2 * bits, u, v, unit % 4))

    forest, extra = [], []
    state = Components(m)
    adjacency = defaultdict(list)
    for depth, u, v, unit in sorted(edges, reverse=True):
        if state.join(u, v):
            forest.append((depth, u, v))
            adjacency[u].append((v, unit))
            adjacency[v].append((u, -unit))
        else:
            extra.append((depth, u, v, unit))

    gauge = [None] * m
    for start in range(m):
        if gauge[start] is not None:
            continue
        gauge[start] = 0
        stack = [start]
        while stack:
            u = stack.pop()
            for v, unit in adjacency[u]:
                if gauge[v] is None:
                    gauge[v] = (gauge[u] + unit) % 4
                    stack.append(v)
    forced_zero = [0] * m
    for depth, u, v, unit in extra:
        twist = (gauge[u] + unit - gauge[v]) % 4
        if twist:
            order = 2 if twist == 2 else 1
            forced_zero[u] = max(forced_zero[u], depth - order)

    free = []
    for depth in range(1, 2 * max(bits for _, bits in depths) + 1):
        state = Components(m)
        for weight, u, v in forest:
            if weight >= depth:
                state.join(u, v)
        components = {state.root(j) for j in range(m)}
        fixed = {state.root(j) for j, order in enumerate(forced_zero) if order >= depth}
        free.append(len(components - fixed))
    return 1 << sum(free), free


def report(word, exponent, bits):
    power = pow(5, exponent, 2 * len(word))
    value = ratio_word(
        (fmpq_poly(list(sigma(word, power))), fmpq_poly(list(word))), len(word), bits
    )
    assert value is not None
    return exponent, bits, value


def congruence_matrix(n, reports, input_factor=None):
    moduli, rows = [], [[] for _ in range(n)]
    for exponent, bits, value in reports:
        ring = DyadicRing(n, bits)
        power = pow(5, exponent, 2 * n)
        moduli.extend([ring.modulus] * n)
        for i in range(n):
            unit = tuple(int(i == j) for j in range(n))
            if input_factor is not None:
                unit = ring.multiply(unit, input_factor)
            rows[i].extend(
                ring.subtract(sigma(unit, power), ring.multiply(value, unit))
            )
    width = len(moduli)
    rows.extend(
        [
            [modulus * int(i == j) for j in range(width)]
            for i, modulus in enumerate(moduli)
        ]
    )
    return fmpz_mat(rows), moduli


def joint_size(n, reports):
    matrix, moduli = congruence_matrix(n, reports)
    hnf = matrix.hnf()
    image_index = prod(int(hnf[j, j]) for j in range(len(moduli)))
    numerator = max(moduli) ** n * image_index
    size, remainder = divmod(numerator, prod(moduli))
    assert not remainder
    return size


def hnf_kernel_basis(n, reports, input_factor=None):
    matrix, moduli = congruence_matrix(n, reports, input_factor)
    width = len(moduli)
    hnf, change = matrix.hnf(transform=True)
    assert not any(entry for row in hnf.tolist()[width:] for entry in row)
    return fmpz_mat([row[:n] for row in change.tolist()[width:]])


def joint_kernel(n, reports):
    """Independent reference with integer HNF on the literal quotient reports."""
    modulus = 1 << max(bits for _, bits, _ in reports)
    basis = hnf_kernel_basis(n, reports)
    determinant = abs(int(basis.det()))
    quotients = (modulus**n) // determinant
    known = modulus * basis.inv()
    assert all(x.q == 1 for row in known.tolist() for x in row)
    inclusion = fmpz_mat([[int(x) for x in row] for row in known.tolist()]).hnf()
    diagonal = [int(inclusion[j, j]) for j in range(n)]
    assert prod(diagonal) == quotients
    return basis.tolist(), diagonal, modulus


def possible_extension(n, reports, exponent, bits):
    """List an additional quotient using only the already supplied reports."""
    depths = [(d, k) for d, k, _ in reports]
    old_max = max(k for _, k in depths)
    assert bits >= old_max
    reference_size = mixed_count(n, depths)[0] << (n * (bits - old_max))
    new_size = mixed_count(n, depths + [(exponent, bits)])[0]
    predicted, remainder = divmod(reference_size, new_size)
    assert not remainder
    room = DyadicRing(n, bits)
    witness = next(
        tuple(map(int, row))
        for row in hnf_kernel_basis(n, reports).tolist()
        if sum(row) % 2
    )
    references = [(d, k, room.one) for d, k in depths]
    power = pow(5, exponent, 2 * n)

    def quotient(word):
        return room.multiply(sigma(word, power), room.power(word, -1))

    values = {room.one}
    for j in range(1, n * bits):
        factor = room.pi_powers[j]
        basis = hnf_kernel_basis(n, references, factor)
        unit = next((row for row in basis.tolist() if sum(row) % 2), None)
        if unit is None:
            continue
        change = quotient(room.add(room.one, room.multiply(factor, unit)))
        before = set(values)
        phase = change
        while phase not in before:
            values.update(room.multiply(value, phase) for value in before)
            phase = room.multiply(phase, change)
            assert len(values) <= predicted
    assert len(values) == predicted
    shift = quotient(witness)
    return {room.multiply(value, shift) for value in values}


def single_control():
    checks = 0
    for n in (8, 16, 32):
        ring = DyadicRing(n, 4)
        for exponent in (1 << j for j in range((n // 2).bit_length() - 1)):
            relative = n // (2 * exponent)
            for t, k in product(
                (0, 1, relative - 1, relative, n // 2 - 1, n - 1), (1, 2, 3)
            ):
                unit = (1, 2) + (0,) * (n - 2)
                word = ring.multiply(unit, ring.pi_powers[t])
                predicted = ((1 << k) * relative) ** (2 * exponent) // (
                    1 + bool(t % relative)
                )
                assert joint_size(n, [report(word, exponent, k)]) == predicted
                checks += 1
    print(f"{checks} single-angle controls with ramified orders through n−1")


def mixed_control():
    rng = Random(3)
    for _ in range(96):
        n = rng.choice((8, 16, 32))
        word = [rng.randint(-3, 3) for _ in range(n)]
        if sum(word) % 2 == 0:
            word[0] += 1
        depths = [
            (rng.randrange(1, n // 2), rng.randint(1, 4))
            for _ in range(rng.randint(1, 4))
        ]
        assert mixed_count(n, depths)[0] == joint_size(
            n, [report(word, d, k) for d, k in depths]
        )
    print("96 mixed-precision unit controls against exact HNF")


def native_control():
    n, prime, omega, cap = 8, 881, 767, 7
    weights = [pow(omega, j, prime) for j in range(n)]
    audited = {x for x in SplitBall(prime, weights, cap).fiber(0, cap) if any(x)}
    source = min(audited, key=lambda x: (energy(x), x))
    assert sum(source) % 2 and energy(source) == cap
    depths = [(1, 2), (2, 3)]
    reports = [report(source, d, k) for d, k in depths]
    number, free = mixed_count(n, depths)
    basis, diagonal, modulus = joint_kernel(n, reports)
    assert prod(diagonal) == number and modulus > 2 * isqrt(cap)
    answer = {
        word
        for word in centered_residues(basis, diagonal, modulus)
        if 0 < energy(word) <= cap and dot(weights, word) % prime == 0
    }
    assert source in answer and answer <= audited
    individual = []
    for d, k in depths:
        amount = mixed_count(n, [(d, k)])[0]
        individual.append(amount << (n * (3 - k)))
    assert number < min(individual)
    extension = possible_extension(n, reports[:1], *depths[1])
    assert len(extension) == 4 and reports[1][2] in extension
    wrong = list(reports)
    d, k, u = wrong[-1]
    q = 1 << k
    wrong[-1] = d, k, tuple((-x) % q for x in u[n // 2 :]) + u[: n // 2]
    wrong_basis, wrong_diagonal, _ = joint_kernel(n, wrong)
    assert prod(wrong_diagonal) < number and all(
        sum(row) % 2 == 0 for row in wrong_basis
    )
    print(
        f"native n={n} p={prime} reports={depths} individual={individual} joint={number} "
        f"free_gaussian_digits={free} verified_candidates={len(answer)} minimum={cap} "
        f"false_report_size={prod(wrong_diagonal)} blind_extension_menu={len(extension)}"
    )


if __name__ == "__main__":
    single_control()
    mixed_control()
    native_control()
