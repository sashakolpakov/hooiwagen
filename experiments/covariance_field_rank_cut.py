"""Recover a quartic-field cut from paired root moments on a native shell."""

from collections import defaultdict
from itertools import product
from math import isqrt

import numpy as np
from flint import fmpz_mat
from native_parametric_direction_lift import short_vectors

N, P, ROOT, CAP = 16, 1601, 109, 5
DEGREE, SLOTS = 4, 4
GATE = (1, 1, 1, 2)
GATE_WEIGHT = 1 << 40
POWERS = tuple(pow(ROOT, j, P) for j in range(N))


def ball(width, remaining, prefix=()):
    if len(prefix) == width:
        yield prefix, remaining
        return
    limit = isqrt(remaining)
    for digit in range(-limit, limit + 1):
        yield from ball(width, remaining - digit * digit, (*prefix, digit))


def residue(word, offset=0):
    return sum(word[j] * POWERS[j + offset] for j in range(len(word))) % P


def energy_slots(word):
    return tuple(sum(v * v for v in word[j::SLOTS]) for j in range(SLOTS))


def half_moments(offset):
    width = N // 2
    total = defaultdict(lambda: np.zeros((width + 1, width + 1), dtype=np.int64))
    gated = defaultdict(lambda: np.zeros((width + 1, width + 1), dtype=np.int64))
    checked = 0
    for word, unused in ball(width, CAP):
        checked += 1
        marker = np.array((1, *word), dtype=np.int64)
        moment = np.outer(marker, marker)
        grades = energy_slots(word)
        label = residue(word, offset)
        total[(sum(grades),), label] += moment
        if all(a <= b for a, b in zip(grades, GATE)):
            gated[grades, label] += moment
    return total, gated, checked


def join_counts(left, right, target):
    width = N // 2
    count = 0
    moment = np.zeros((N, N), dtype=np.int64)
    for (grades, label), a in left.items():
        complement = tuple(t - g for g, t in zip(grades, target))
        if min(complement) < 0:
            continue
        b = right.get((complement, -label % P))
        if b is None:
            continue
        count += int(a[0, 0]) * int(b[0, 0])
        moment[:width, :width] += a[1:, 1:] * b[0, 0]
        moment[width:, width:] += b[1:, 1:] * a[0, 0]
        cross = np.outer(a[1:, 0], b[1:, 0])
        moment[:width, width:] += cross
        moment[width:, :width] += cross.T
    return count, moment


def physical_index(slot, degree):
    return slot + SLOTS * degree


def signed_slot_coefficient(slot, basis_power, result_power):
    exponent = result_power - basis_power
    return physical_index(slot, exponent % DEGREE), 1 if exponent >= 0 else -1


def lifted_metric(moment, slots):
    shifts = [(j, s) for j in slots for s in range(DEGREE)]
    weighted_rows = []
    for j, s in shifts:
        row = []
        for h, t in shifts:
            value = 0
            for power in range(DEGREE):
                i, first_sign = signed_slot_coefficient(j, s, power)
                l, second_sign = signed_slot_coefficient(h, t, power)
                value += first_sign * second_sign * int(moment[i, l])
            row.append(value)
        weighted_rows.append(row)
    return fmpz_mat(weighted_rows)


def independent_slots(equations):
    kernel, dimension = (
        fmpz_mat(equations).nullspace()
        if equations
        else (
            fmpz_mat(N, N, [int(i == j) for i, j in product(range(N), repeat=2)]),
            N,
        )
    )
    current = []
    slots = []
    for slot in range(SLOTS):
        block = [
            [int(kernel[physical_index(slot, j), col]) for col in range(dimension)]
            for j in range(DEGREE)
        ]
        if fmpz_mat([*current, *block]).rank() > len(current):
            current.extend(block)
            slots.append(slot)
        if len(slots) == 2:
            return tuple(slots)
    return tuple(slots)


def physical_equations(slots, coefficients):
    result = []
    for power in range(DEGREE):
        row = [0] * N
        for local_slot, slot in enumerate(slots):
            for s in range(DEGREE):
                j, sign = signed_slot_coefficient(slot, s, power)
                row[j] += sign * coefficients[local_slot * DEGREE + s]
        result.append(row)
    return result


def covariance_cut(moment, mass):
    equations = []
    reports = []
    width = 2 * DEGREE
    length_factor = 16 * (width + 1)
    bound = 2 * DEGREE * CAP
    scale = 64 * SLOTS * length_factor**2 * bound
    while len(slots := independent_slots(equations)) == 2:
        mean_numerator = lifted_metric(moment, slots)
        regularized = fmpz_mat(
            [
                [
                    scale * int(mean_numerator[j, k]) + (mass if j == k else 0)
                    for k in range(width)
                ]
                for j in range(width)
            ]
        )
        reduced, change = regularized.lll(rep="gram", gram="exact", transform=True)
        assert change * regularized * change.transpose() == reduced
        assert abs(change.det()) == 1
        assert 2 * SLOTS * reduced[0, 0] < mass * scale
        coefficients = tuple(map(int, change.tolist()[0]))
        reports.append((slots, sum(a * a for a in coefficients), int(reduced[0, 0])))
        equations.extend(physical_equations(slots, coefficients))
    assert len(equations) == (SLOTS - 1) * DEGREE
    assert fmpz_mat(equations).rank() == len(equations)
    return equations, reports, scale


def native_lift(equations):
    column = [*zip(*equations, POWERS), (0,) * len(equations) + (-P,)]
    echelon, transform = fmpz_mat(column).hnf(transform=True)
    rows = [
        row[:N]
        for row, image in zip(transform.tolist(), echelon.tolist())
        if not any(image)
    ]
    assert len(rows) == DEGREE
    return [[int(x) for x in row] for row in fmpz_mat(rows).hnf().lll().tolist()]


def audit():
    physical = 0
    native = set()
    for word, remaining in ball(N, CAP):
        physical += 1
        if any(word) and residue(word) == 0:
            assert not remaining
            native.add(word)
    gate = {word for word in native if energy_slots(word) == GATE}
    return native, gate, physical


def run():
    assert pow(ROOT, N, P) == P - 1
    left, gated_left, count_left = half_moments(0)
    right, gated_right, count_right = half_moments(N // 2)
    counts = [join_counts(left, right, (c,))[0] for c in range(1, CAP)]
    total, total_moment = join_counts(left, right, (CAP,))
    inside, gated_moment = join_counts(gated_left, gated_right, GATE)
    assert counts == [0] * (CAP - 1) and (total, inside) == (128, 8)
    mass = total + (GATE_WEIGHT - 1) * inside
    moment = total_moment + (GATE_WEIGHT - 1) * gated_moment
    assert np.trace(moment) == CAP * mass
    equations, reports, scale = covariance_cut(moment, mass)
    assert (total - inside) * scale * DEGREE * CAP < mass
    basis = native_lift(equations)
    words, nodes = short_vectors(basis, CAP, stop_first=False)
    found = set(words)
    native, gate, physical = audit()
    assert len(native) == total and len(gate) == inside
    assert found == gate
    assert all(all(energy_slots(word)) for word in found)
    print(f"Two half lists of {count_left} and {count_right} records")
    print(f"Native counts through grade {CAP}: {[*counts, total]}")
    print(f"Gate {GATE}, mass {mass}, {total - inside} weight-one native outliers")
    print(f"Relations (slots, coefficient energy, regularized numerator): {reports}")
    print(f"Common denominator {mass * scale}; three strict field rank drops")
    print(
        f"Final rank {len(basis) // DEGREE}, {nodes} nodes, {len(found)} shortest words"
    )
    print(f"Independent full ball checked {physical} words")


if __name__ == "__main__":
    run()
