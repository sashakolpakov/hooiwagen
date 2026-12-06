"""Renew exact grade cuts behind one fixed auxiliary residue gate."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd, isqrt

import numpy as np
from conditional_section_carry_cut import reduced_forms, section_basis, shrink
from conductor_profile_dual_cut import (
    affordable_fiber,
    cut_profile,
    grade_profiles,
    rational_rows,
)
from congruence_dither_anchors import SplitBall, dot, energy, native_rows
from flint import fmpq, fmpq_mat
from scipy.optimize import linprog


def primitive_rows(equations):
    for row in equations:
        cleared, _ = fmpq_mat([row]).numer_denom()
        integers = tuple(map(int, cleared.tolist()[0]))
        divisor = gcd(*integers)
        yield tuple(x // divisor for x in integers)


class GradeGate:
    """Only states lying on a complete grade-and-modulus path are retained."""

    def __init__(self, equations, grades, degree, modulus, stats):
        rows = tuple(primitive_rows(equations))
        zero = (0,) * len(rows)
        states, written = {(0, zero): 0}, []
        for i, column in enumerate(zip(*rows)):
            grade = grades[i // degree]
            last = i % degree == degree - 1
            following, edges = {}, []
            for (spent, label), tail in states.items():
                radius = isqrt(grade - spent)
                stats["gate_build_digit_trials"] += 2 * radius + 1
                for digit in range(-radius, radius + 1):
                    spent_next = spent + digit * digit
                    if last and spent_next != grade:
                        continue
                    code = tuple(
                        (a + digit * b) % modulus for a, b in zip(label, column)
                    )
                    key = (0 if last else spent_next, code)
                    head = following.setdefault(key, len(following))
                    edges.append((tail, head, digit))
            stats["gate_build_edges"] += len(edges)
            states = following
            written.append(edges)

        self.layers = []
        accept = states.get((0, zero))
        if accept is None:
            return
        supported = {accept: 0}
        for edges in reversed(written):
            previous, kept = {}, []
            for tail, head, digit in edges:
                if head in supported:
                    source = previous.setdefault(tail, len(previous))
                    kept.append((source, supported[head], digit))
            stats["gate_retained_edges"] += len(kept)
            grouped = defaultdict(list)
            for tail, head, digit in kept:
                grouped[head].append((tail, digit))
            self.layers.append(
                (
                    kept,
                    np.asarray(kept).T,
                    tuple(grouped[i] for i in range(len(supported))),
                )
            )
            supported = previous
        self.layers.reverse()

    def float_extremum(self, costs, stats):
        scores = [np.zeros(1)]
        for cost, (edges, arrays, incoming) in zip(costs, self.layers):
            values = np.full(len(incoming), -np.inf)
            tails, heads, digits = arrays
            np.maximum.at(values, heads, scores[-1][tails] + digits * cost)
            scores.append(values)
            stats["float_dp_edges"] += len(edges)
        head, reverse_word = 0, []
        for i in reversed(range(len(costs))):
            stats["float_back_edges"] += len(self.layers[i][2][head])
            tail, digit = max(
                self.layers[i][2][head],
                key=lambda pair: scores[i][pair[0]] + pair[1] * costs[i],
            )
            head = tail
            reverse_word.append(digit)
        return scores[-1][0], tuple(reversed(reverse_word))

    def integral_max(self, costs, stats):
        scores = (0,)
        for cost, (edges, _, incoming) in zip(costs, self.layers):
            scores = tuple(
                max(scores[src] + z * cost for src, z in row) for row in incoming
            )
            stats["exact_dp_edges"] += len(edges)
        return scores[0]


def qualify(row, equations, gate, stats):
    """Float LP proposals with bounded separation. Accept only exact certificates."""
    target = np.asarray(tuple(map(float, row)))
    matrix = np.asarray([tuple(map(float, line)) for line in equations])
    upper, witness = gate.float_extremum(target, stats)
    proposal = np.zeros(len(equations))
    points = {witness, tuple(-x for x in witness)}
    for _ in range(32):
        if upper < 1 - 1e-8:
            break
        selected = np.asarray(sorted(points))
        result = linprog(
            [0.0] * len(equations) + [1.0],
            A_ub=np.column_stack((selected @ matrix.T, -np.ones(len(points)))),
            b_ub=-(selected @ target),
            bounds=(None, None),
            method="highs",
        )
        stats["gate_lp"] += 1
        if not result.success or result.fun >= 1 - 1e-8:
            return False
        proposal = result.x[:-1]
        upper, witness = gate.float_extremum(target + proposal @ matrix, stats)
        if witness in points:
            break
        points.add(witness)
    if upper >= 1 - 1e-8:
        return False
    multipliers = [Fraction(float(t)).limit_denominator(10**6) for t in proposal]
    multipliers = [fmpq(t.numerator, t.denominator) for t in multipliers]
    extension = [x + dot(multipliers, col) for x, col in zip(row, zip(*equations))]
    cleared, scale = fmpq_mat([extension]).numer_denom()
    return gate.integral_max(tuple(map(int, cleared.tolist()[0])), stats) < int(scale)


def gated_shrink(section, grades, degree, powers, prime, stats, modulus=53):
    size = len(powers)
    if not section or size - len(section) <= 4:
        return section
    gate = GradeGate(section[:2], grades, degree, modulus, stats)
    stats["gates"] += 1
    if not gate.layers:
        stats["gated_empty"] += 1
        return None
    while size - len(section) > 4:
        basis = section_basis(section, powers, prime)
        rows = reduced_forms(basis, grades, degree)
        accepted = [row for row in rows if qualify(row, section, gate, stats)]
        if not accepted:
            break
        proposed = rational_rows(section + accepted, size)
        increment = len(proposed) - len(section)
        assert increment > 0
        stats["gated_renewals"] += 1
        stats["gated_exact_rows"] += len(accepted)
        stats["gated_rank_drop"] += increment
        section = proposed
    return section


def replay(n=16, prime=47809, root=21588, lanes=4, primary_only=False):
    weights = tuple(pow(root, i, prime) for i in range(n))
    cap = min(map(energy, native_rows(prime, weights))) - 1
    degree = n // lanes
    stats, extra, prior = Counter(), Counter(), Counter()
    found, wins, falls, escalations = set(), Counter(), [], []
    for profile in grade_profiles(lanes, cap):
        active = tuple(j for j, value in enumerate(profile) if value)
        if not active:
            continue
        sites = tuple(j + k * lanes for j in active for k in range(degree))
        powers = [weights[i] for i in sites]
        grades = [profile[j] for j in active]
        section = cut_profile(powers, prime, grades, degree, prior, signed=True)
        if section is None:
            continue
        section = shrink(section, grades, degree, powers, prime, prior, optimise=True)
        if section is None:
            continue
        rank = len(powers) - len(section)
        section = gated_shrink(section, grades, degree, powers, prime, stats)
        if section is None:
            continue
        if not primary_only and len(powers) - len(section) > 4:
            moduli = (
                (61, 67, 73, 83, 97, 127, 251)
                if len(section) >= 2
                else (251, 997, 2503)
            )
            for modulus in moduli:
                section = gated_shrink(
                    section, grades, degree, powers, prime, extra, modulus
                )
                after = len(powers) - len(section) if section is not None else 0
                escalations.append((profile, modulus, after))
                if section is None or after <= 4:
                    break
        if section is None:
            continue
        after = len(powers) - len(section)
        if after > 4:
            falls.append((profile, rank, after))
        for local in affordable_fiber(section, grades, degree, powers, prime, stats):
            word = [0] * n
            for site, value in zip(sites, local):
                word[site] = value
            wins[profile, rank, after] += 1
            for _ in range(degree):
                found.add(tuple(word))
                word = [-z for z in word[-lanes:]] + word[:-lanes]
    truth = {v for v in SplitBall(prime, weights, cap).fiber(0, cap) if any(v)}
    assert len(truth) == 32 and min(map(energy, truth)) == 8 and found == truth
    assert all(final <= 4 for _, _, final in wins)
    if not primary_only:
        assert not falls and not stats["fallback_pairs"]
    print("Gate stats", dict(stats), flush=True)
    print("Escalation stats", dict(extra), "attempts", escalations, flush=True)
    print("Remaining fallback profiles with before/after ranks", falls, flush=True)
    print("Winner profiles/rank before/rank after", dict(wins), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--primary-only", action="store_true")
    replay(primary_only=parser.parse_args().primary_only)
