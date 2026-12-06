"""Recover a native word using root marks and a positive filtered density."""

from collections import defaultdict
from math import isqrt

from flint import arb
from foreign_pair_field_line import CAP, POWERS, N, P, ball, residue
from native_mark_list_recovery import filter_weights

DIGIT_CAP = isqrt(CAP)
ALPHABET = tuple(range(-DIGIT_CAP, DIGIT_CAP + 1))
WIDTH = len(ALPHABET)
DECOY = (2, 1, 1, 1, 0, 0, 0, 0)


def valid_mark(mark, gate):
    return mark < WIDTH and (gate is None or mark == gate + DIGIT_CAP)


def marked_sums(local_mark, gate, decoy_weight, weights):
    states = {(0, 0, 0): 1}
    for i, power in enumerate(POWERS):
        updated = defaultdict(int)
        for (energy, mark, score), weight in states.items():
            for digit in ALPHABET:
                new_energy = energy + digit * digit
                if new_energy > CAP:
                    continue
                new_mark = mark + WIDTH * local_mark(i, digit)
                if i == 0:
                    new_mark += digit + DIGIT_CAP
                # Discard scores that cannot reach the desired low mark bins.
                if new_mark >= WIDTH:
                    continue
                key = new_energy, new_mark, (score + power * digit) % P
                updated[key] += weight
        states = updated

    total = 0
    filtered = arb(0)
    for (energy, mark, score), weight in states.items():
        if energy == CAP and valid_mark(mark, gate):
            total += weight
            filtered += weight * weights[score]
    if decoy_weight:
        mark = WIDTH * sum(local_mark(i, digit) for i, digit in enumerate(DECOY))
        mark += DECOY[0] + DIGIT_CAP
        if valid_mark(mark, gate):
            total += decoy_weight
            filtered += decoy_weight * weights[residue(DECOY)]
    return total, filtered


def root_sums(pins, gate, decoy_weight, weights):
    def squared_discrepancy(i, digit):
        return (digit - pins[i]) ** 2 if i < len(pins) else 0

    return marked_sums(squared_discrepancy, gate, decoy_weight, weights)


def box_descent(weights, epsilon, radius):
    bounds = [(-radius, radius) for _ in range(N)]

    def measure():
        def violations(i, digit):
            lo, hi = bounds[i]
            return int(digit < lo or digit > hi)

        return marked_sums(violations, None, 0, weights)

    raw, filtered = measure()
    assert filtered > epsilon * raw
    tests = 1
    for i in range(N):
        low, high = bounds[i]
        while low < high:
            mid = (low + high) // 2
            bounds[i] = (low, mid)
            raw, filtered = measure()
            tests += 1
            if filtered > epsilon * raw:
                high = mid
            else:
                assert filtered <= epsilon * raw
                low = mid + 1
                bounds[i] = (low, high)
        assert bounds[i] == (low, low)
    return tuple(lo for lo, _ in bounds), tests


def main():
    assert sum(c * c for c in DECOY) == CAP and residue(DECOY)
    # This initializes the written finite filter before any target or gate is chosen.
    weights = tuple(weight**2 for weight in filter_weights())
    epsilon = arb(1) / 4095**2
    assert all(weight <= epsilon for weight in weights[1:])
    attempts = []
    recovered = []
    for decoy_weight in (0, 2**45):
        pins = ()
        gate = None
        trials = 1
        raw, filtered = root_sums(pins, gate, decoy_weight, weights)
        assert raw == 5504 + decoy_weight
        root_passed = filtered > epsilon * raw
        assert root_passed == (not decoy_weight)
        if not root_passed:
            for option in ALPHABET:
                trials += 1
                count, value = root_sums(pins, option, decoy_weight, weights)
                if value > epsilon * count:
                    gate = option
                    break
            else:
                raise AssertionError("Expected one certified root gate")
        for _ in range(N):
            for digit in ALPHABET:
                trials += 1
                count, value = root_sums((*pins, digit), gate, decoy_weight, weights)
                if value > epsilon * count:
                    pins = (*pins, digit)
                    break
            else:
                raise AssertionError("A positive root sum must have a positive child")
        recovered.append(pins)
        attempts.append((decoy_weight, gate, trials))

    # A separate descent uses perturbed ratio estimates, not exact signed tests.
    low_density = arb(1) / 1000
    tolerance = (low_density - epsilon) / (4 * N + 4)
    raw, filtered = root_sums((), None, 0, weights)
    assert filtered / raw > low_density > epsilon
    pins = ()
    ratio_tests = 1
    for _ in range(N):
        candidates = []
        for index, digit in enumerate(ALPHABET):
            ratio_tests += 1
            raw, filtered = root_sums((*pins, digit), None, 0, weights)
            if raw:
                ratio = filtered / raw
                shift = float(tolerance) / 2 * (1 if index % 2 == 0 else -1)
                estimate = float(ratio) + shift
                assert abs(arb(estimate) - ratio) < tolerance
                candidates.append((estimate, digit))
        _, digit = max(candidates)
        pins = (*pins, digit)
    recovered.append(pins)
    assert ratio_tests == 1 + N * WIDTH

    wide_bound = 2**20
    word, box_tests = box_descent(weights, epsilon, wide_bound)
    recovered.append(word)
    assert box_tests <= 1 + N * (2 * wide_bound).bit_length()

    shell = {word for energy, word in ball(CAP) if energy and not residue(word)}
    assert len(shell) == 16 and all(sum(x * x for x in word) == CAP for word in shell)
    assert set(recovered) <= shell
    assert attempts == [(0, None, 22), (2**45, -1, 24)]
    print(f"Root trials (foreign decoy weight, extra digit gate, tests): {attempts}")
    print(f"Perturbed ratio descent root tests: {ratio_tests}")
    print(f"Binary box descent (radius {wide_bound}): {box_tests} root tests")
    print(
        f"Verified {len(recovered)} unguided witness descents within a shell of {len(shell)}"
    )


if __name__ == "__main__":
    main()
