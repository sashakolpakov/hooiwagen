"""Exact finite audits of normalized same-parent syndromes and local joins."""

from collections import Counter
from itertools import product
from math import isqrt


def energy(word):
    return sum(digit * digit for digit in word)


def add(left, right):
    return tuple(a + b for a, b in zip(left, right))


def subtract(left, right):
    return tuple(a - b for a, b in zip(left, right))


def residue(word, weights, prime):
    return sum(digit * weight for digit, weight in zip(word, weights)) % prime


def words_through(length, budget):
    if length == 0:
        yield ()
        return
    radius = isqrt(budget)
    for digit in range(-radius, radius + 1):
        for suffix in words_through(length - 1, budget - digit * digit):
            yield (digit,) + suffix


def native_shell(length, prime, root, cap):
    weights = tuple(pow(root, i, prime) for i in range(length))
    assert pow(root, length, prime) == prime - 1
    counts = Counter()
    native = []
    for word in words_through(length, cap):
        grade = energy(word)
        counts[grade] += 1
        if grade and residue(word, weights, prime) == 0:
            native.append(word)
    minimum = min(map(energy, native))
    return (
        weights,
        minimum,
        [word for word in native if energy(word) == minimum],
        counts,
    )


def allocations(word, lanes):
    active_lanes = {i for lane in lanes for i in lane}
    assert len(active_lanes) == 2 * len(lanes)
    if any(abs(word[i]) != 1 for i in active_lanes):
        return ()
    cap = (energy(word) + 1) // 2
    pivot_left = [0] * len(word)
    for i, digit in enumerate(word):
        if i not in active_lanes and energy(pivot_left) + digit * digit <= cap - len(
            lanes
        ):
            pivot_left[i] = digit
    result = []
    for selected in product(*lanes):
        left = pivot_left.copy()
        for i in selected:
            left[i] = word[i]
        right = subtract(word, left)
        assert energy(left) <= cap and energy(right) <= cap
        result.append(tuple(left))
    return tuple(result)


def difference_law(children, order):
    law = Counter()
    for selected in product(children, repeat=order):
        key = tuple(subtract(child, selected[0]) for child in selected[1:])
        law[key] += 1
    return law


def shifted_join(lefts, parent, lane, weights, prime):
    for left, other in product(lefts, repeat=2):
        difference = subtract(left, other)
        if any(digit != 0 for i, digit in enumerate(difference) if i not in lane):
            continue
        corrected = add(parent, difference)
        if residue(corrected, weights, prime) == 0:
            yield difference, corrected


def phase_control():
    length, prime, root, cap = 8, 881, 767, 7
    weights, minimum, shell, counts = native_shell(length, prime, root, cap)
    assert minimum == 7 and len(shell) == 16 and sum(counts.values()) == 12_369
    reference = (1, -1, 1, -1, -1, 0, 1, -1)
    lanes = ((1, 2), (3, 4), (6, 7))
    assert reference in shell
    children = allocations(reference, lanes)
    laws = {order: difference_law(children, order) for order in (2, 3)}
    labels = []
    foreign_passes = []
    for reverse in product((False, True), repeat=len(lanes)):
        flipped = {i for lane, flag in zip(lanes, reverse) if flag for i in lane}
        word = tuple(
            -digit if i in flipped else digit for i, digit in enumerate(reference)
        )
        moved = allocations(word, lanes)
        shift = tuple(
            -digit if i in flipped else 0 for i, digit in enumerate(reference)
        )
        assert set(moved) == {add(left, shift) for left in children}
        assert all(difference_law(moved, order) == law for order, law in laws.items())
        assert len({residue(left, weights, prime) for left in moved}) == len(moved)
        label = residue(word, weights, prime)
        labels.append(label)
        passes = sum(
            bool(tuple(shifted_join(moved, word, lane, weights, prime)))
            for lane in lanes
        )
        if label:
            assert passes <= 1
            foreign_passes.append(passes)
        else:
            assert passes == len(lanes)
    assert len(set(labels)) == 8 and labels.count(0) == 1
    print(
        f"phase control p={prime} minimum={minimum} audited_words={sum(counts.values())} minima={len(shell)}"
    )
    print(
        f"parents={len(labels)} residues={sorted(labels)} left_allocations_per_parent={len(children)}"
    )
    print(
        f"literal_difference_law_sizes={[len(law) for law in laws.values()]} foreign_lane_passes={foreign_passes}"
    )


def local_dictionary(length, lane, weights, prime):
    result = {}
    for signs in product((-1, 1), repeat=len(lane)):
        parent = [0] * length
        for i, sign in zip(lane, signs):
            parent[i] = sign
        for left, right in product(lane, repeat=2):
            if left == right:
                continue
            difference = [0] * length
            difference[left] = parent[left]
            difference[right] = -parent[right]
            difference = tuple(difference)
            key = residue(difference, weights, prime)
            result[key] = min(
                result.get(key, difference), difference, key=lambda d: (energy(d), d)
            )
    return result


def shortening_control():
    length, prime, root, cap = 8, 97, 8, 7
    weights, minimum, shell, counts = native_shell(length, prime, root, 4)
    assert minimum == 4 and len(shell) == 16
    lanes = ((0, 2), (4, 7))
    left, right = [local_dictionary(length, lane, weights, prime) for lane in lanes]
    collisions = sorted((left.keys() & right.keys()) - {0})
    assert len(collisions) == 2
    found = [subtract(left[key], right[key]) for key in collisions]
    assert all(word in shell and energy(word) == 4 for word in found)
    print(
        f"shortening control p={prime} trial_cap={cap} exact_minimum={minimum} audited_words={sum(counts.values())}"
    )
    print(
        f"dictionary_sizes={[len(left), len(right)]} shared_keys={collisions} returned_energies={list(map(energy, found))}"
    )
    tried = 0
    for parent in product((-1, 0, 1), repeat=length):
        if energy(parent) != cap or residue(parent, weights, prime) == 0:
            continue
        children = allocations(parent, lanes)
        if not children:
            continue
        tried += 1
        hits = [
            tuple(shifted_join(children, parent, lane, weights, prime))
            for lane in lanes
        ]
        if all(hits):
            (first, lift1), (second, lift2) = (hit[0] for hit in hits)
            difference = subtract(first, second)
            assert difference in found and difference == subtract(lift1, lift2)
            assert energy(lift1) == energy(lift2) == cap + 2
            print(
                f"first_double_hit_parent={parent} parent_residue={residue(parent, weights, prime)}"
            )
            print(
                f"parents_tested={tried} compatible_pairs_per_lane={list(map(len, hits))} returned_difference={difference}"
            )
            break
    else:
        raise AssertionError("no parent witnessed both local corrections")


if __name__ == "__main__":
    phase_control()
    shortening_control()
