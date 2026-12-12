"""Acquire an upper profile and an integral lift in an actual native overflow."""

from collections import Counter
from fractions import Fraction

from congruence_dither_anchors import SplitBall, energy
from determinant_slack_profile import (
    conjugate,
    embeds,
    exact_sqrt,
    gram,
    ideal_basis,
    lll_on_gram,
    mul_matrix,
    nearest_plane,
    vec,
    vector_poly,
)
from deterministic_gram_lll import nearest_integer
from flint import fmpq, fmpq_mat, fmpq_poly
from overflow_difference_jets import ChildMoments
from overflow_regression_cuts import first_overflow, terminal_targets
from overflow_vector_source import polynomial_fit, trace


def envelope(covariance):
    n = covariance.nrows()
    return fmpq_poly(
        [
            sum((-1) ** (j + lag >= n) * covariance[(j + lag) % n, j] for j in range(n))
            / (2 * n)
            for lag in range(n)
        ]
    )


def run():
    n, prime, root, grade, cap = 8, 337, 191, 6, 45
    field = fmpq_poly([1] + [0] * (n - 1) + [1])
    weights = tuple(
        (pow(root, j, prime) + prime // 2) % prime - prime // 2 for j in range(n)
    )
    scale, live, edges, _, _ = first_overflow(weights, prime, grade, cap)
    layer = max(range(1, n), key=lambda i: len(live[i]))
    first_work, higher_work = Counter(), Counter()
    first = ChildMoments(n + 1, 2)
    left = first.side(edges, layer, first_work)
    total = fmpq_mat(n, n)
    charts = []
    for terminal, target in terminal_targets(edges, prime, scale):
        right = first.side(edges, layer, first_work, terminal)
        for bridge in sorted(left.keys() & right.keys()):
            joint = first.product(left[bridge], first.shift(right[bridge], target))
            _, covariance = polynomial_fit(joint, 1, list(range(n)))
            total += covariance
            charts.append((trace(covariance), bridge, terminal, target, covariance))

    width_limit = (2 ** (n // 2)) * prime
    higher = ChildMoments(n + 1, 4)
    left = higher.side(edges, layer, higher_work)
    rhs = {}
    limit = len(charts)
    for upgraded, (_, bridge, terminal, target, covariance) in enumerate(
        sorted(charts, key=lambda chart: (-chart[0], chart[1], chart[2], chart[3])), 1
    ):
        if terminal not in rhs:
            rhs[terminal] = higher.side(edges, layer, higher_work, terminal)
        joint = higher.product(
            left[bridge], higher.shift(rhs[terminal][bridge], target)
        )
        _, sharpened = polynomial_fit(joint, 2, list(range(n)))
        total += sharpened - covariance
        w = envelope(total)
        norm = exact_sqrt(field.resultant(w))
        if norm < width_limit:
            break
    else:
        raise AssertionError(f"No spectral threshold after {limit} upgrades")

    assert all(value > 0 for value in embeds(w, n))
    inverse = mul_matrix(w, field).inv()
    metric = inverse.transpose() * inverse
    profile = vector_poly(
        nearest_plane(
            ideal_basis(root, prime, n, real=True), metric, vec(fmpq(3, 4) * w, n)
        )
    )
    assert profile[0] == grade and all(value > 0 for value in embeds(w - profile, n))
    assert any(
        nearest_integer(Fraction(int(w[j].p), int(w[j].q))) != profile[j]
        for j in range(n)
    )
    cofactor = exact_sqrt(field.resultant(profile)) / prime
    assert cofactor.q == 1
    power = int(cofactor.p).bit_length() - 1
    assert cofactor == 2**power
    allocated = mul_matrix(fmpq_poly([1, -1]) ** power, field) * ideal_basis(
        root, prime, n
    )
    profile_metric = mul_matrix(profile, field).inv()
    axes = lll_on_gram(allocated, profile_metric)
    assert gram(axes, profile_metric) == fmpq_mat(
        [[int(i == j) for j in range(n)] for i in range(n)]
    )
    assert all(axes[i, 0].q == 1 for i in range(n))
    word = tuple(int(axes[i, 0]) for i in range(n))
    generator = fmpq_poly(list(word))
    assert generator * conjugate(generator, n) % field == profile
    assert sum(a * b for a, b in zip(word, weights)) % prime == 0
    assert energy(word) == grade

    truth = {f for f in SplitBall(prime, weights, grade).fiber(0, grade) if any(f)}
    assert word in truth and {energy(f) for f in truth} == {grade}
    assert len(truth) == 2 * n
    print(
        f"p={prime}, scale={scale}, higher fits={upgraded}/{limit}, "
        f"mean trace slack={float(w[0] - grade):.9f}, norm ratio={float(norm / prime):.9f}"
    )
    print(
        f"profile={profile.coeffs()}, original word={word}, weighted Gram=I, "
        f"arc updates degree1={first_work['child_moment_updates']} "
        f"degree2={higher_work['child_moment_updates']}"
    )


if __name__ == "__main__":
    run()
