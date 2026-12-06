"""Acquire a spectral cover of a native coefficient ball and verify every field fiber.

By default a fixed-anchor conductor walk first supplies an incumbent. Its
predecessor sets the search budget. The floating-point volume and Fourier
estimates only order input-derived candidates. Acceptance uses exact rational
linear algebra and exact integer enumeration. --bound tests a specified budget.
The complete verification can be expensive when projected lists are large.
"""
import argparse
from itertools import combinations
import json
from math import ceil, exp, gcd, isqrt, lcm, lgamma, log, pi

import numpy as np
from flint import fmpq_mat, fmpz, fmpz_mat
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from multiplicative_gaussian_replay import rotate
from native_support_sphere import sphere
from conductor_quotient_proposals import (
    DEFAULT_N, DEFAULT_P, DEFAULT_OMEGA, combination, gram_matrix, gram_minors,
    projection, rows_to_ints, shortest_coefficients,
)
from fixed_anchor_quotient_walk import run as fixed_anchor_walk


def identity(n):
    return fmpz_mat([[int(i == j) for j in range(n)] for i in range(n)])


def physical_projectors(seed):
    n = len(seed)
    direction = fmpz_mat([rotate(seed, 2 * j) for j in range(n // 2)])
    off_line = fmpq_mat(identity(n)) - direction.transpose() * (
        direction * direction.transpose()).inv() * direction
    shift = fmpz_mat([rotate(row, 1) for row in identity(n).tolist()])
    return off_line, shift * off_line * shift.transpose()


def check_cover(rows, bound, charts):
    """A strict PSD margin suffices. Return None if a leading pivot is nonpositive."""
    n = len(rows[0])
    surplus = fmpq_mat(identity(n)) * sum(2 * weight * cap for _, weight, cap in charts)
    for i, weight, _ in charts:
        first, second = physical_projectors(rows[i])
        surplus -= bound * weight * (first + second)
    denominator = lcm(*(int(x.denominator) for x in surplus.entries()))
    mat = [[int(x * denominator) for x in row] for row in surplus.tolist()]
    assert mat == list(map(list, zip(*mat)))
    content = gcd(*(x for row in mat for x in row))
    if not content:
        return None
    mat = [[x // content for x in row] for row in mat]
    previous, sizes = 1, []
    for k in range(n):
        pivot = mat[k][k]
        if pivot <= 0:
            return None
        sizes.append(pivot.bit_length())
        for i in range(k + 1, n):
            for j in range(k + 1, i + 1):
                numerator = pivot * mat[i][j] - mat[i][k] * mat[j][k]
                mat[i][j], rem = divmod(numerator, previous)
                assert rem == 0
        previous = pivot
    return {"strictly_positive_leading_minors": n, "smallest_minor_bits": min(sizes),
            "largest_minor_bits": max(sizes)}


def list_coefficients(gram, bound, affine=False):
    """List all nonzero words in the ball, optionally fixing the last coefficient at one."""
    data, minors = gram_minors(gram)
    rank = len(gram)
    coefficients = [0] * rank
    answers = set()
    nodes = 0

    def visit(j, spent):
        nonlocal nodes
        nodes += 1
        if j < 0:
            if spent:
                answers.add(tuple(coefficients))
            return
        pivot, previous = minors[j + 1], minors[j]
        shift = sum(coefficients[l] * data[l][j] for l in range(j + 1, rank))
        radius = isqrt((bound * pivot - spent) * previous)
        low, high = -((radius + shift) // pivot), (radius - shift) // pivot
        for value in range(low, high + 1):
            coefficients[j] = value
            num = previous * spent + (pivot * value + shift) ** 2
            sub, rem = divmod(num, pivot)
            assert rem == 0
            visit(j - 1, sub)

    if affine:
        coefficients[-1] = 1
        if minors[rank] <= bound * minors[rank - 1]:
            visit(rank - 2, minors[rank])
    else:
        visit(rank - 1, 0)
    return answers, nodes


def check_chart(rows, index, bound, cap, p, omega):
    n = len(rows)
    d = n // 2
    kernel, image, lifts, scale = projection(rows, rows[index], d)
    gram = gram_matrix(image)
    content = gcd(*(x for row in gram for x in row))
    primitive = [[x // content for x in row] for row in gram]
    answers, projection_nodes = list_coefficients(primitive, (cap * scale ** 2) // content)
    projected_count = len(answers)

    image_matrix = fmpz_mat(image)
    rotated = fmpz_mat([rotate(row, 2) for row in image])
    action = rotated * image_matrix.transpose() * (
        image_matrix * image_matrix.transpose()).inv()
    assert all(v.denominator == 1 for v in action.entries())
    action = fmpz_mat([[int(x) for x in row] for row in action.tolist()])
    assert rotated == action * image_matrix and action ** d == -identity(d)
    columns = tuple(zip(*rows_to_ints(action)))

    orbits, fiber_nodes, witness = 0, 0, None
    while answers:
        c = next(iter(answers))
        cur = c
        for _ in range(2 * d):
            answers.remove(cur)
            cur = tuple(sum(x * y for x, y in zip(cur, column)) for column in columns)
        assert cur == c
        orbits += 1
        fiber = kernel + [list(combination(c, lifts))]
        coeff, nodes = shortest_coefficients(gram_matrix(fiber), bound, affine=True)
        fiber_nodes += nodes
        if coeff:
            witness = combination(coeff[0], fiber)
            assert evaluate(witness, omega, p) == 0 and 0 < energy(witness) <= bound
            break
    pure, zero_nodes, aborted = sphere(kernel, bound, None)
    assert not aborted
    if pure is not None:
        witness = pure
        assert evaluate(witness, omega, p) == 0 and 0 < energy(witness) <= bound
    if witness is None:
        assert 2 * d * orbits == projected_count and not answers
    return {"direction": index, "projection_cap": cap, "nonzero_projected": projected_count,
            "orbits_priced": orbits, "projection_nodes": projection_nodes,
            "fiber_nodes": fiber_nodes, "zero_fiber_nodes": zero_nodes, "witness": witness}


def scaled_ceiling(bound, ratio):
    # Avoid overflow when bound has more bits than a floating-point exponent.
    numerator, denominator = float(ratio).as_integer_ratio()
    return max(1, -((-bound * numerator) // denominator))


def candidate_menus(rows, p, bound, weight_limit=16):
    """Rank by estimated ball volumes, charging both supports of every pair."""
    n = len(rows)
    d = n // 2
    power = d / 2
    phase = np.exp(np.arange(n) * pi * 1j / n)
    diagonals, logvolumes = [], []
    for row in rows:
        kernel, _, _, _ = projection(rows, row, d)
        mat = fmpz_mat(kernel)
        determinant = int((mat * mat.transpose()).det())
        size = max(map(abs, row))
        approx = np.array([x / size for x in row])
        mag = np.abs(np.fft.ifft(phase * approx)) ** 2
        other = np.roll(mag, d)
        diag = np.divide(other, mag + other, out=np.full(n, .5), where=(mag + other) > 0)
        diagonals.append(diag)
        logvolumes.append(power * (log(pi) + log(bound)) - lgamma(power + 1)
                          + .5 * log(determinant) - log(p))

    ranked = {}

    def score(menu):
        terms = [logvolumes[i] + power * (log(cap) - log(bound)) for i, _, cap in menu]
        maximum = max(terms)
        ranked[menu] = maximum + log(sum(exp(v - maximum) for v in terms))

    for i in range(n):
        cap = min(bound, scaled_ceiling(bound, max(diagonals[i])))
        score(((i, 1, cap),))
        score(((i, 1, bound),))
    if power > 1:
        for i, j in combinations(range(n), 2):
            for left in range(1, weight_limit):
                for right in range(1, weight_limit + 1 - left):
                    if gcd(left, right) != 1:
                        continue
                    alpha = max(left * diagonals[i] + right * diagonals[j])
                    logs = ((log(left) - logvolumes[i]) / (power - 1),
                            (log(right) - logvolumes[j]) / (power - 1))
                    a, b = (exp(v - max(logs)) for v in logs)
                    target = alpha / (left * a + right * b)
                    cap_i = scaled_ceiling(bound, target * a)
                    cap_j = scaled_ceiling(bound, target * b)
                    if max(cap_i, cap_j) < bound:
                        score(((i, left, cap_i), (j, right, cap_j)))
    # A tie in the approximate ordering has no effect on exact verification.
    return sorted(ranked, key=lambda menu: (ranked[menu], menu))


def run(n=DEFAULT_N, p=DEFAULT_P, omega=DEFAULT_OMEGA, bound=None):
    if n < 4 or n & (n - 1) or not fmpz(p).is_prime() or p == 2 or pow(omega, n, p) != p - 1:
        raise ValueError("Require a dyadic degree at least four and a native split prime/root.")
    if bound is not None and bound < 0:
        raise ValueError("The lower search bound must be nonnegative.")
    incumbent, word = None, None
    rows = reduce_rows(native_basis(n, p, omega), .99)
    if bound is None:
        found = fixed_anchor_walk(n, p, omega, edits=1, first_edge_only=True)
        incumbent = found["best_including_input"]
        path = found["winning_path"]
        word = path["word"] if path else min(rows, key=energy)
        assert energy(word) == incumbent and evaluate(word, omega, p) == 0
        bound = incumbent - 1
    if not bound:
        return {"input": [n, p, omega], "bound": 0, "excluded_through": 0,
                "attained_word": word, "certified_minimum": incumbent}
    ordered = candidate_menus(rows, p, bound)
    for trial, menu in enumerate(ordered, 1):
        cert = check_cover(rows, bound, menu)
        if cert is None:
            continue
        charts = [check_chart(rows, i, bound, cap, p, omega) for i, _, cap in menu]
        empty = all(chart["witness"] is None for chart in charts)
        return {"input": [n, p, omega], "bound": bound, "attained_word": word,
                "excluded_through": bound if empty else None,
                "certified_minimum": incumbent if empty else None,
                "candidate_menus": len(ordered), "exact_psd_trials": trial,
                "menu": menu, "spectral": cert, "charts": charts}
    return {"input": [n, p, omega], "bound": bound, "attained_word": word,
            "candidate_menus": len(ordered), "menu": None, "certified_minimum": None}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=DEFAULT_N)
    parser.add_argument("--p", type=int, default=DEFAULT_P)
    parser.add_argument("--omega", type=int, default=DEFAULT_OMEGA)
    parser.add_argument("--bound", type=int)
    args = parser.parse_args()
    print(json.dumps(run(args.n, args.p, args.omega, args.bound), indent=2))
