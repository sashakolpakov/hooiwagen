"""Descend through real conductor subfields after artificial CM reflections.

Run with python-flint installed. The default replay starts from every
nonpreserving center/phase of cm_reflection_targets, without invoking its
fixed-space pricer. At each real edge it tests only individual exact-LLL
basis rows strictly longer than the best row in that basis. The direction
chooses a saturated subfield line. A rank-two Gauss reduction prices the
terminal lattice. The original native residue DP runs after selection.

The rule is an incomplete search: there may be no proposed directions in a
node, or none may retain a minimum. On the selected degree-16 fixture LLL
already displays a minimum in the winning parent and quartic bases. Those
rows are excluded from the directional menu.
"""

import argparse
import json
from collections import Counter
from functools import lru_cache
from math import isqrt

from flint import fmpq_poly, fmpz_mat

from cm_reflection_targets import (
    DEFAULT_INPUT, conjugate, dot, fixed_equation, multiply,
    reference_minimum, reflected_prime_denominator, source_menu,
)


def rows_of(matrix):
    return tuple(tuple(map(int, row)) for row in matrix.tolist())


def energy(word):
    return dot(word, word)


def positive_sign(word):
    if next(x for x in word if x) > 0:
        return word
    return tuple(-x for x in word)


def automorphism(word, exponent):
    n = len(word)
    out = [0] * n
    for i, x in enumerate(word):
        j = i * exponent % (2 * n)
        out[j % n] += x if j < n else -x
    return tuple(out)


def native_basis(n, p, powers):
    rows = [[p] + [0] * (n - 1)]
    for j in range(1, n):
        row = [0] * n
        row[0], row[j] = -powers[j], 1
        rows.append(row)
    return fmpz_mat(rows)


def subfield_axis(parent, guide, step):
    """Intersect the parent integrally with guide * Q(X^step + X^-step)."""
    n = len(guide)
    rank = n // (2 * step)
    generator = [0] * n
    generator[step] += 1
    generator[n - step] -= 1
    axis_rows = [guide]
    for _ in range(1, rank):
        axis_rows.append(multiply(axis_rows[-1], generator))

    # The columns span all rational equations for the proposed subspace.
    equations, nullity = fmpz_mat(axis_rows).nullspace()
    assert nullity == n - rank
    parent_matrix = fmpz_mat(parent)
    images = parent_matrix * equations
    reduced, transform = images.hnf(transform=True)
    assert transform * images == reduced and abs(transform.det()) == 1
    # A unimodular row transform makes the zero rows an integral kernel basis.
    indices = [i for i, row in enumerate(reduced.tolist()) if not any(row)]
    assert len(indices) == rank
    transformed = (transform * parent_matrix).tolist()
    return rows_of(fmpz_mat([transformed[i] for i in indices]).hnf())


def gauss_shortest(basis):
    """Gauss reduction with its exact two-dimensional stopping criterion."""
    first, second = basis
    while True:
        if energy(first) > energy(second):
            first, second = second, first
        q = energy(first)
        nearest = (2 * dot(first, second) + q) // (2 * q)
        second = tuple(b - nearest * a for a, b in zip(first, second))
        if energy(second) >= q:
            assert 2 * abs(dot(first, second)) <= q
            return positive_sign(first)


def real_edge_isometric(guide, step):
    """Test the proposed semilinear map on the parent in its inherited metric."""
    n = len(guide)
    modulus = 2 * n // step
    square = multiply(guide, conjugate(guide))
    # In coordinates f=guide*y for y in F, squared length is the trace
    # form with weight Tr(K/F)(guide*bar(guide)).
    conjugates = [automorphism(square, e) for e in range(1, 2 * n, 2)
                  if e % modulus in (1, modulus - 1)]
    weight = tuple(map(sum, zip(*conjugates)))
    return automorphism(weight, 1 + n // step) == weight


def preserves_parent_lattice(parent, guide, exponent, prime, powers):
    """Test a*sigma(x)/sigma(a) on an integral basis of the saturated parent."""
    n = len(guide)
    modulus = fmpq_poly([0, 1]) ** n + 1
    denominator = fmpq_poly(list(automorphism(guide, exponent)))
    gcd, reciprocal, _ = denominator.xgcd(modulus)
    assert gcd == 1
    factor = fmpq_poly(list(guide)) * reciprocal % modulus
    for row in parent:
        image = factor * fmpq_poly(list(automorphism(row, exponent))) % modulus
        if image.denom() != 1 or sum(int(image[i]) * powers[i] for i in range(n)) % prime:
            return False
    # The rational parent is preserved, and this map squares to the identity
    # on that parent, so containment implies equality of the lattices.
    return True


def explore(n, prime, omega):
    if n < 4 or n & (n - 1) or prime < 3 or pow(omega, n, prime) != prime - 1:
        raise ValueError("expected dyadic n >= 4 and an evaluation root of order 2n")
    if any(prime % j == 0 for j in range(2, isqrt(prime) + 1)):
        raise ValueError("expected prime modulus")
    powers = [pow(omega, i, prime) for i in range(n)]
    centers, trials, native_count = source_menu(n, prime, powers)
    original = rows_of(native_basis(n, prime, powers))
    level_stats = {}
    binary_prices = 0

    @lru_cache(maxsize=None)
    def descend(parent, step):
        nonlocal binary_prices
        dimension = len(parent)
        if dimension == 2:
            binary_prices += 1
            word = gauss_shortest(parent)
            return energy(word), word, ()
        assert dimension > 2
        stats = level_stats.setdefault(dimension, Counter())
        stats["parents"] += 1
        reduced = rows_of(fmpz_mat(parent).lll(delta=0.99, gram="exact"))
        lengths = tuple(map(energy, reduced))
        best_row = min(lengths)
        unique_children = set()
        best = None
        # Reverse basis order fixes ties without inspecting discarded short rows.
        for i in reversed(range(dimension)):
            if lengths[i] == best_row:
                continue
            stats["longer_row_proposals"] += 1
            guide = positive_sign(reduced[i])
            child = subfield_axis(parent, guide, 2 * step)
            if child in unique_children:
                continue
            unique_children.add(child)
            stats["distinct_children_per_parent"] += 1
            result = descend(child, 2 * step)
            if result is not None and (best is None or result[0] < best[0]):
                value, word, tail = result
                edge = (step, i, guide, lengths)
                best = value, word, (edge,) + tail
        if not unique_children:
            stats["parents_without_proposals"] += 1
        return best

    selected = None
    winners = []
    eligible = charts = solved = 0
    for center in centers:
        denominator = reflected_prime_denominator(center, prime)
        if denominator == 1:
            continue
        eligible += 1
        for phase in range(2):
            charts += 1
            # (1+X)/conj(1+X)=X. This is an exact rational chart for the
            # fixed space; the subsequent saturation includes all integral lifts.
            seed = center
            if phase:
                seed = multiply(center, (1, 1) + (0,) * (n - 2))
            parent = subfield_axis(original, seed, 1)
            result = descend(parent, 1)
            if result is None:
                continue
            solved += 1
            value, word, path = result
            if selected is None or value < selected[0]:
                selected = value, word, path, center, phase, denominator, parent
                winners = []
            if value == selected[0]:
                winners.append((center, phase))

    report = {
        "native": [n, prime, omega], "source_trials": trials,
        "native_sources": native_count, "source_orbits": len(centers),
        "nonpreserving_orbits": eligible, "first_charts": charts,
        "first_charts_with_binary_candidate": solved,
        "real_edge_work": level_stats, "distinct_binary_prices": binary_prices,
    }
    if selected is None:
        return report
    value, word, path, center, phase, denominator, parent = selected
    assert dot(word, powers) % prime == 0 and not any(fixed_equation(word, center, phase))
    edge_details = []
    for step, i, guide, lengths in path:
        # For f,guide in the same parent line, f/guide lies in its real
        # field. The nontrivial relative automorphism fixes f/guide iff
        # f lies on the proposed lower-field line.
        exponent = 1 + n // step
        assert multiply(word, automorphism(guide, exponent)) == multiply(guide, automorphism(word, exponent))
        assert energy(guide) > min(lengths)
        edge_details.append({
            "parent_degree": len(parent), "basis_index": i,
            "parent_row_energies": lengths, "guide": guide, "guide_energy": energy(guide),
            "semilinear_map_isometric_on_parent": real_edge_isometric(guide, step),
            "semilinear_map_preserves_parent_lattice": preserves_parent_lattice(
                parent, guide, exponent, prime, powers
            ),
        })
        parent = subfield_axis(parent, guide, 2 * step)
    assert len(parent) == 2
    rational_line = subfield_axis(parent, word, n // 2)
    assert len(rational_line) == 1 and positive_sign(rational_line[0]) == word
    reference, updates = reference_minimum(n, prime, omega, value)
    report.update(
        center=center, phase=phase, denominator_of_reflected_p=denominator,
        first_charts_attaining_selected_energy=len(winners), real_path=edge_details,
        degree_chain=[d["parent_degree"] for d in edge_details] + [2, 1],
        binary_basis=parent, rational_direction=word, energy=value,
        independent_minimum=reference, reference_operations=updates,
    )
    if (n, prime, omega) == DEFAULT_INPUT:
        assert (trials, native_count, len(centers), eligible, charts) == (823680, 424, 53, 35, 70)
        assert (solved, len(winners), binary_prices) == (70, 3, 792)
        assert level_stats[8] == {"parents": 70, "longer_row_proposals": 468,
                                  "distinct_children_per_parent": 324}
        assert level_stats[4] == {"parents": 324, "longer_row_proposals": 927,
                                  "distinct_children_per_parent": 792, "parents_without_proposals": 3}
        assert [d["guide_energy"] for d in edge_details] == [10, 10]
        assert edge_details[0]["guide"] != edge_details[1]["guide"]
        assert [d["semilinear_map_isometric_on_parent"] for d in edge_details] == [False, True]
        assert all(d["semilinear_map_preserves_parent_lattice"] for d in edge_details)
        assert report["degree_chain"] == [8, 4, 2, 1]
        assert value == reference == 5
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", type=int, nargs="*", help="degree prime root")
    args = parser.parse_args()
    triple = args.native or DEFAULT_INPUT
    if len(triple) != 3:
        parser.error("pass degree prime root, or use the default")
    print(json.dumps(explore(*triple), indent=2))
