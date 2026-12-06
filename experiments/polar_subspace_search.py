"""Discover directions on which a binary quadratic system has small polar span."""

from itertools import combinations
from random import Random

from quadratic_carry_readout import (
    affine_space,
    brute,
    carry_form,
    gauss_sum,
    graph_checks,
    lift,
    polar_reduce,
    support,
)


def value(form, x):
    return sum(x & term == term for term in form) % 2


def restrict_form(form, offset, frame):
    constant = value(form, offset)
    first = [value(form, offset ^ row) for row in frame]
    result = {0} if constant else set()
    for i, reading in enumerate(first):
        if reading ^ constant:
            result.add(1 << i)
    for i, j in combinations(range(len(frame)), 2):
        if constant ^ first[i] ^ first[j] ^ value(form, offset ^ frame[i] ^ frame[j]):
            result.add((1 << i) | (1 << j))
    return result


def radical(form, n):
    rows = [0] * n
    for term in form:
        if term.bit_count() == 2:
            i, j = support(term)
            rows[i] ^= 1 << j
            rows[j] ^= 1 << i
    return affine_space(n, [(row, 0) for row in rows])[1]


def find_subspace(forms, n, k, r):
    """Return a verified subspace, or None after exhausting the (k,r) search."""
    if min(n, k, r) < 0:
        raise ValueError("Dimensions and search budgets must be nonnegative")
    nodes = 0

    def visit(frame, remaining):
        nonlocal nodes
        nodes += 1
        live, _ = polar_reduce([restrict_form(form, 0, frame) for form in forms])
        if len(live) <= r:
            return frame
        if not remaining:
            return None
        for mask in range(1, 1 << (r + 1)):
            combination = set()
            for i in support(mask):
                combination ^= live[i]
            kernel = radical(combination, len(frame))
            loss = len(frame) - len(kernel)
            if 0 < loss <= 2 * remaining:
                found = visit([lift(0, frame, row) for row in kernel], remaining - 1)
                if found is not None:
                    return found
        return None

    return visit([1 << i for i in range(n)], k), nodes


def complement(frame, n):
    pivots = {}

    def independent(row):
        while row:
            p = row.bit_length() - 1
            if p not in pivots:
                pivots[p] = row
                return True
            row ^= pivots[p]
        return False

    for row in frame:
        assert independent(row)
    return [1 << i for i in range(n) if independent(1 << i)]


def count_with_subspace(forms, n, frame, pins=()):
    """Count all cosets using a single discovered space of directions."""
    extra = complement(frame, n)
    total = 0
    pinned_forms = []
    for mask, bit in pins:
        affine = {1 << i for i in support(mask)}
        if bit:
            affine.add(0)
        pinned_forms.append(affine)
    for choice in range(1 << len(extra)):
        offset = lift(0, extra, choice)
        restricted = [restrict_form(f, offset, frame) for f in [*forms, *pinned_forms]]
        live, linear = polar_reduce(restricted)
        flat = affine_space(len(frame), linear)
        if flat is None:
            continue
        base, directions = flat
        live = [restrict_form(f, base, directions) for f in live]
        signed_sum = 0
        for freq in range(1 << len(live)):
            phase = set()
            for i in support(freq):
                phase ^= live[i]
            signed_sum += gauss_sum(phase, len(directions))
        assert signed_sum >= 0 and signed_sum % (1 << len(live)) == 0
        total += signed_sum >> len(live)
    return total


def check():
    rng = Random(701)
    for n in range(2, 9):
        # An invertible change of basis hides the common factor of the quadratics.
        frame = [1 << j for j in range(n)]
        for _ in range(3 * n):
            i, j = rng.sample(range(n), 2)
            frame[i] ^= frame[j]
        shared = {(1 << 1) | (1 << 2)} if n > 2 else set()
        forms = []
        for j in range(1, n):
            form = {1 | (1 << j), 1 << j}
            if j % 2:
                form ^= shared
            forms.append(restrict_form(form, 0, frame))
        recovered, _ = find_subspace(forms, n, 1, 1)
        assert recovered is not None and n - len(recovered) <= 2
        truth = [x for x in range(1 << n) if all(not value(f, x) for f in forms)]
        for mask in range(n + 1):
            counted = count_with_subspace(forms, n, recovered, [(mask, 0)])
            assert counted == sum((mask & x).bit_count() % 2 == 0 for x in truth)

    n = 8
    h = [0] + [1] * (n - 1)
    matrix = [[h[(i - j) % n] * (1 if i >= j else -1) for j in range(n)] for i in range(n)]
    checks = graph_checks(matrix, [(-1) ** j for j in range(n)], [1] * n)
    parities = [
        (sum((a % 2) << j for j, a in enumerate(row)), target % 2) for row, target in checks
    ]
    base, directions = affine_space(2 * n, parities)
    forms = [carry_form(row, target, base, directions) for row, target in checks]
    original_rank = len(polar_reduce(forms)[0])
    assert original_rank > 1
    recovered, nodes = find_subspace(forms, len(directions), 1, 1)
    assert recovered is not None
    cost = count_with_subspace(forms, len(directions), recovered)
    true_words = brute(2 * n, checks, ())
    assert cost == len(true_words)
    print("Input degree, affine dimension, original polar span", n, len(directions), original_rank)
    print(
        "Search nodes, attained codimension, exact chart count",
        nodes,
        len(directions) - len(recovered),
        cost,
    )


if __name__ == "__main__":
    check()
