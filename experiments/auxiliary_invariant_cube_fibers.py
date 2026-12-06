"""Audit conjugate auxiliary profiles on an actual empty rounded sign cube."""

from fractions import Fraction

import numpy as np
from flint import fmpz
from overflow_regression_cuts import first_overflow, terminal_targets


def actual_cube():
    n = 64
    prime = 105312291668557186697918027683670432318895095400549111254310978049
    root = 100565021806602599317774497773751139014431395937064296644601994449
    assert fmpz(prime).is_prime() and pow(root, n, prime) == prime - 1
    weights = [
        (pow(root, i, prime) + prime // 2) % prime - prime // 2 for i in range(n)
    ]
    left = [i for i in range(n // 2) if 4 * abs(weights[i]) >= prime][:12]
    right = [i for i in range(n // 2, n) if 4 * abs(weights[i]) >= prime][:12]
    sites = left + right
    budget = len(sites)
    assert len(left) == len(right) == 12 and (4 * budget) ** (n // 2) < prime
    scale, live, edges, _, width = first_overflow(weights, prime, budget, budget)
    assert scale == 1 and width == budget + 1
    state = (0, 0)
    for site, row in enumerate(edges):
        transitions = {(src, digit): (dest, error) for src, dest, digit, error in row}
        if site in sites:
            positive, negative = transitions[state, 1], transitions[state, -1]
            assert positive == (negative[0], -negative[1])
            state = positive[0]
        else:
            state, error = transitions[state, 0]
            assert error == 0
        if site + 1 == n // 2:
            assert state == (12, 0) and state in live[n // 2]
    assert (state, 0) in set(terminal_targets(edges, prime, scale))
    return n, sites


def signed_histogram(shifts, prime, marked):
    counts = np.zeros((prime, prime), dtype=np.int64)
    counts[0, 0] = 1
    for i, shift in enumerate(shifts):
        plus = np.roll(counts, shift, axis=(0, 1))
        minus = np.roll(counts, tuple(-x for x in shift), axis=(0, 1))
        counts = plus - minus if i in marked else plus + minus
    return counts


def norm_projection(counts, residues):
    grouped = np.zeros(len(counts), dtype=np.int64)
    np.add.at(grouped, residues, counts.reshape(-1))
    return grouped


def run():
    n, sites = actual_cube()
    prime = 257
    root = next(a for a in range(1, prime) if pow(a, n, prime) == prime - 1)
    shifts = [(pow(root, i, prime), pow(root, -i, prime)) for i in sites]
    population = 1 << len(sites)
    residues = (np.arange(prime)[:, None] * np.arange(prime)[None, :] % prime).ravel()
    unmarked = signed_histogram(shifts, prime, ())
    norm_counts = norm_projection(unmarked, residues)
    uniform_multiplicity = np.full(prime, prime - 1, dtype=np.int64)
    uniform_multiplicity[0] = 2 * prime - 1
    expected_scaled = population * uniform_multiplicity
    assert int(unmarked.sum()) == int(norm_counts.sum()) == population
    assert int(unmarked.min()) > 0

    # Each row sum bounds the operator norm of the Hermitian error matrix.
    # Feature 0 is one. Feature i > 0 is sign i - 1.
    diagonal_error = np.abs(prime * prime * norm_counts - expected_scaled)
    row_errors = np.tile(diagonal_error, (len(sites) + 1, 1))
    for i in range(len(sites) + 1):
        for j in range(i):
            marked = tuple(k - 1 for k in (i, j) if k)
            counts = signed_histogram(shifts, prime, marked)
            scaled_error = prime * prime * np.abs(norm_projection(counts, residues))
            row_errors[i] += scaled_error
            row_errors[j] += scaled_error
    relative_error = max(
        Fraction(int(a), int(b))
        for a, b in zip(row_errors.max(axis=0), expected_scaled)
    )
    print(
        f"grade {len(sites)}, {population:,} original sign paths, auxiliary prime/root {prime}/{root}"
    )
    print(
        f"joint conjugate cells: {int(unmarked.min())} to {int(unmarked.max())} paths"
    )
    print(
        f"nonzero norm cells: {int(norm_counts[1:].min()):,} to {int(norm_counts[1:].max()):,} paths"
    )
    print(f"zero norm cell: {int(norm_counts[0]):,} paths")
    print(
        f"all norm-conditioned degree-one Gram relative error ≤ {float(relative_error):.9f}"
    )
    assert relative_error < 1


if __name__ == "__main__":
    run()
