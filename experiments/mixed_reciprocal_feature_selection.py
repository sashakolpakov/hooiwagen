"""Select words on two prescribed native score slices using mixed linear masks.

Run this file alongside reciprocal_feature_selection.py, with python-flint installed.
The selector uses only energy, score, digit DP, and a fixed input gauge prefix.
"""
from math import isqrt
from random import Random

from flint import fmpz_mod_poly_ctx, fq_default_ctx
from reciprocal_feature_selection import DigitTransfers, centered_roots, decode, parity, words


def field_and_point():
    degree, middle = 2281, 715
    ring = fmpz_mod_poly_ctx(2)
    x = ring.gen()
    modulus = x**degree + x**middle + 1
    assert modulus.is_irreducible()
    field = fq_default_ctx(modulus=modulus, var="z")
    rng = Random(12122026)
    u = field([rng.getrandbits(1) for _ in range(degree)])
    assert not u.is_zero()
    return field, u


def field_bits(value):
    return sum(int(a) << i for i, a in enumerate(value.polynomial().coeffs()))


class LinearGaugeTransfers(DigitTransfers):
    """Use the same pinned-monomial digit DP for 1 and the individual digit bits."""

    def __init__(self, roots, energy, field, u):
        self.n = len(roots)
        self.radius = isqrt(energy)
        self.bits = (2 * self.radius).bit_length()
        self.field = field
        self.digits = range(-self.radius, self.radius + 1)
        self.pos = [[u**(digit * a) for digit in self.digits] for a in roots]
        self.neg = [[u**(-digit * a) for digit in self.digits] for a in roots]
        self.tail_score_norms = [
            sum(k * k for k in range(i + 1, self.n + 1)) for i in range(self.n + 1)
        ]
        self.transitions = 0
        features = [0] + [1 << i for i in range(self.n * self.bits)]
        self.tables = [self.monomial_table(m) for m in features]


class MixedMasks:
    """Eliminate evaluated columns carrying the XOR of their original feature masks."""

    def __init__(self, augmentation):
        self.augmentation = augmentation
        self.columns = {}
        self.equations = {}

    def add(self, column, mask):
        while column:
            k = column.bit_length() - 1
            if k not in self.columns:
                self.columns[k] = (column, mask)
                return
            old_column, old_mask = self.columns[k]
            column ^= old_column
            mask ^= old_mask
        # A dependency annihilates all surviving reciprocal bins. Move its RHS
        # (dot product with the augmentation) into the constant feature slot.
        equation = mask ^ parity(mask & self.augmentation)
        while equation:
            k = equation.bit_length() - 1
            if k not in self.equations:
                self.equations[k] = equation
                return
            equation ^= self.equations[k]


def bit_candidates(equations, dimension):
    """Solve an echelon system with at most one free digit bit."""
    assert 0 not in equations
    free = [i for i in range(1, dimension + 1) if i not in equations]
    assert len(free) <= 1
    for setting in range(1 << len(free)):
        value = 1 + sum(((setting >> j) & 1) << i for j, i in enumerate(free))
        for k, row in sorted(equations.items()):
            if parity(value & row):
                value ^= 1 << k
        yield value >> 1


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def select(n, p, omega, energy, scores, last_gauge):
    field, u = field_and_point()
    roots = centered_roots(n, p, omega)
    radius = isqrt(energy)
    bits = (2 * radius).bit_length()
    dimension = n * bits
    systems = {}
    logs = {score: [] for score in scores}
    columns = {score: 0 for score in scores}
    completed = {}
    template_max = 0
    shifts = {}
    transitions = 0

    for gauge in range(1, last_gauge + 1):
        lifted = [(gauge * a + p // 2) % p - p // 2 for a in roots]
        carry_max = isqrt(energy * dot(lifted, lifted)) // p
        transfer = LinearGaugeTransfers(lifted, energy, field, u)
        # The lift is bounded by sqrt(e ||h||²), including on the native set.
        # Thus |V-pj|/p is at most 2*carry_max whenever the division is exact.
        current_max = 2 * carry_max
        new_templates = [
            field_bits(u**(p * k) + u**(-p * k))
            for k in range(template_max + 1, current_max + 1)
        ]
        for j in range(-carry_max, carry_max + 1):
            if j not in shifts:
                shifts[j] = (u**(-p * j), u**(p * j))
        for score in scores:
            if score in completed:
                continue
            data = [table(0, energy, score) for table in transfer.tables]
            augmentation = sum((count % 2) << i for i, (_, _, count) in enumerate(data))
            if score not in systems:
                systems[score] = MixedMasks(augmentation)
            system = systems[score]
            assert augmentation == system.augmentation
            for template in new_templates:
                system.add(template, 0)
            for j in range(-carry_max, carry_max + 1):
                left, right = shifts[j]
                for i, (positive, negative, _) in enumerate(data):
                    system.add(field_bits(positive * left + negative * right), 1 << i)
                columns[score] += len(data)
            rank = len(system.equations)
            if not logs[score] or logs[score][-1][1] != rank:
                logs[score].append((gauge, rank))
            if rank >= dimension - 1:
                completed[score] = gauge
        template_max = max(template_max, current_max)
        transitions += transfer.transitions
        if len(completed) == len(scores):
            break

    assert set(completed) == set(scores), "Funded prefix did not reach the candidate cap"
    # Only now materialize the remaining assignments on either slice.
    answers = {}
    for score in scores:
        candidates = [
            decode(z, n, bits, radius)
            for z in bit_candidates(systems[score].equations, dimension)
        ]
        winners = [
            x for x in candidates
            if dot(x, x) == energy and dot(x, range(1, n + 1)) == score and dot(x, roots) % p == 0
        ]
        print(f"score={score} prefix-ranks={logs[score]} feature columns={columns[score]} "
              f"candidates={candidates} verified={winners}")
        answers[score] = winners
    print(f"Local digit transitions through the two stopping prefixes: {transitions}")
    return answers


if __name__ == "__main__":
    n, p, omega, energy = 8, 337, 191, 6
    scores = (-7, -21)
    answers = select(n, p, omega, energy, scores, last_gauge=14)
    # Independent enumeration after selection, including the lower shells.
    omega_powers = [pow(omega, i, p) for i in range(n)]
    reference = {s: [] for s in scores}
    for e in range(1, energy + 1):
        for x in words(n, e):
            if dot(x, omega_powers) % p == 0:
                assert e == energy
                t = dot(x, range(1, n + 1))
                if t in reference:
                    reference[t].append(x)
    assert all(len(reference[s]) == 1 and reference[s] == answers[s] for s in scores)
    print("PASS independent minimum and both isolated witnesses")
