"""Select native words using mixed linear masks.

Run this file alongside reciprocal_feature_selection.py, with python-flint installed.
Pass --input-only to search successive energies and scores from the native triple.
"""
import argparse
from collections import Counter
from math import isqrt
from random import Random

from flint import fmpz_mod_poly_ctx, fq_default_ctx
from reciprocal_feature_selection import (
    DigitTransfers, audit_minimum, centered_roots, decode, parity, words,
)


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


def bit_candidates(equations, dimension, max_free=1):
    """Enumerate a budgeted binary echelon system with constant bit one."""
    if 0 in equations:
        return
    free = [i for i in range(1, dimension + 1) if i not in equations]
    assert len(free) <= max_free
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


def ordinary_populations(n, bound):
    table = {(0, 0): 1}
    transitions = 0
    for weight in range(1, n + 1):
        following = Counter()
        for (energy, score), count in table.items():
            radius = isqrt(bound - energy)
            for digit in range(-radius, radius + 1):
                following[energy + digit**2, score + weight * digit] += count
                transitions += 1
        table = following
    return table, transitions


def input_only(n, p, omega):
    """Find a witness with fixed work caps. Unresolved scores can contain shorter words."""
    side = 1
    while (side + 1)**n <= p:
        side += 1
    bound = n * side**2
    populations, population_work = ordinary_populations(n, bound)
    field, point = field_and_point()
    roots = centered_roots(n, p, omega)
    weights = tuple(range(1, n + 1))
    gauge_cap = min(2 * n, p - 1)
    max_free = n.bit_length() + 1
    shifts = {0: (field(1), field(1))}
    templates = {}
    stats = Counter(population_updates=population_work)
    cache = {}
    last_radius = 0
    prior_transitions = 0
    for energy in range(1, bound + 1):
        radius = isqrt(energy)
        if radius != last_radius:
            prior_transitions += sum(t.transitions for t, _ in cache.values())
            cache.clear()
            last_radius = radius
        score_cap = isqrt(energy * dot(weights, weights))
        for score in range(-score_cap, 1):  # Negation covers positive scores.
            stats["scores"] += 1
            if not populations[energy, score]:
                stats["empty_populations"] += 1
                continue
            system = None
            used_templates = 0
            for gauge in range(1, gauge_cap + 1):
                if gauge not in cache:
                    lifted = [(gauge*a + p//2) % p - p//2 for a in roots]
                    transfer = LinearGaugeTransfers(lifted, energy, field, point)
                    cache[gauge] = transfer, dot(lifted, lifted)
                transfer, squared_row = cache[gauge]
                dimension = n * transfer.bits
                carry_cap = isqrt(energy * squared_row) // p
                data = [table(0, energy, score) for table in transfer.tables]
                augmentation = sum((count % 2) << i for i, (_, _, count) in enumerate(data))
                if system is None:
                    system = MixedMasks(augmentation)
                assert system.augmentation == augmentation
                for k in range(used_templates + 1, 2 * carry_cap + 1):
                    if k not in templates:
                        templates[k] = field_bits(point**(p*k) + point**(-p*k))
                    system.add(templates[k], 0)
                    stats["template_columns"] += 1
                used_templates = max(used_templates, 2 * carry_cap)
                stats["gauges"] += 1
                for carry in range(-carry_cap, carry_cap + 1):
                    if carry not in shifts:
                        shifts[carry] = point**(-p*carry), point**(p*carry)
                    left, right = shifts[carry]
                    for i, (positive, negative, count) in enumerate(data):
                        value = field_bits(positive*left + negative*right) if count else 0
                        system.add(value, 1 << i)
                    stats["carries"] += 1
                    stats["feature_columns"] += len(data)
                if 0 not in system.equations and dimension - len(system.equations) > max_free:
                    continue
                stats["slices_within_candidate_cap"] += 1
                found = []
                for z in bit_candidates(system.equations, dimension, max_free):
                    stats["verified_assignments"] += 1
                    x = decode(z, n, transfer.bits, radius)
                    evaluation = dot(roots, x)
                    if dot(x, x) == energy and dot(weights, x) == score and evaluation % p == 0:
                        found.append((score, evaluation // p, x))
                if found:
                    stats["weighted_digit_updates"] = prior_transitions + sum(
                        t.transitions for t, _ in cache.values()
                    )
                    print(f"Input {(n, p, omega)}, box bound {bound}, first hit at energy {energy}, "
                          f"score {score}, gauge {gauge}: {found}")
                    print(f"Work through the first hit: {dict(stats)}")
                    return energy, found
                break
            else:
                stats["over_budget_scores"] += 1
    raise ValueError("No verified witness within the search budget")


def designated_replay():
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


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-only", action="store_true")
    if parser.parse_args().input_only:
        native = (8, 337, 191)
        minimum_candidate, hits = input_only(*native)
        audit_minimum(*native, minimum_candidate, hits)
    else:
        designated_replay()
