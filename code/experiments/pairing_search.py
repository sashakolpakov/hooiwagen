"""Exact finite replay of the elementary pairing-mistake decoder.

The lattice has coordinates Z^d and rational positive definite Gram G.
Probe rows are integral covectors, with Mahalanobis squared norm <= T2.
Targets lie in shift+Z^d, within squared distance B of center. The search
uses exact Fraction arithmetic and an explicit node/storage cap. CAP is
incomplete work, never an infeasibility answer.

Modes "enumerate" and "optimize" explore the same signed-update tree
completely and deduplicate its verified points. A capped run may return
partial points and an uncertified best energy, never a certified minimum.

This replays the elementary decoder, not a full upstream SVP algorithm or
a constructor of short spanning dual probes.
Run: python3 experiments/pairing_search.py
Optional larger chain: python3 experiments/pairing_search.py --index17-chain
"""

import argparse
from collections import deque
from fractions import Fraction as F
from itertools import product
from math import isqrt
import json


def transpose(matrix):
    return tuple(zip(*matrix))


def multiply(left, right):
    return tuple(
        tuple(sum(x * y for x, y in zip(row, column))
              for column in zip(*right))
        for row in left
    )


def apply(matrix, vector):
    return tuple(sum(x * y for x, y in zip(row, vector)) for row in matrix)


def inverse(matrix):
    size = len(matrix)
    rows = [
        [F(value) for value in row] + [F(i == j) for j in range(size)]
        for i, row in enumerate(matrix)
    ]
    for column in range(size):
        pivot = next(i for i in range(column, size) if rows[i][column])
        rows[column], rows[pivot] = rows[pivot], rows[column]
        factor = rows[column][column]
        rows[column] = [value / factor for value in rows[column]]
        for i in range(size):
            if i != column:
                factor = rows[i][column]
                rows[i] = [
                    first - factor * second
                    for first, second in zip(rows[i], rows[column])
                ]
    result = tuple(tuple(row[size:]) for row in rows)
    assert multiply(matrix, result) == tuple(
        tuple(F(i == j) for j in range(size)) for i in range(size)
    )
    return result


def energy(gram, vector):
    return sum(x * y for x, y in zip(vector, apply(gram, vector)))


def difference(left, right):
    return tuple(x - y for x, y in zip(left, right))


def half_up(value):
    shifted = value + F(1, 2)
    return shifted.numerator // shifted.denominator


def independent_rows(matrix):
    """Choose pivot rows by rational elimination, with no minor enumeration."""
    echelon, indices = {}, []
    for index, original in enumerate(matrix):
        row = list(map(F, original))
        for pivot, old in sorted(echelon.items()):
            factor = row[pivot]
            row = [x - factor * y for x, y in zip(row, old)]
        pivot = next((j for j, value in enumerate(row) if value), None)
        if pivot is not None:
            factor = row[pivot]
            echelon[pivot] = [value / factor for value in row]
            indices.append(index)
    assert len(indices) == len(matrix[0]), "The probes must span."
    return indices


class PairingSearch:
    def __init__(self, gram, probes, norm_bound_squared):
        self.gram = tuple(tuple(map(F, row)) for row in gram)
        self.probes = tuple(tuple(map(F, row)) for row in probes)
        self.T2 = F(norm_bound_squared)
        assert self.T2 > 0
        assert self.gram == transpose(self.gram)
        assert all(value.denominator == 1
                   for row in self.probes for value in row)
        self.gram_inverse = inverse(self.gram)
        # Exact LDL positivity, independent of the test-instance construction.
        size = len(gram)
        lower, diagonal = [[F(i == j) for j in range(size)]
                           for i in range(size)], []
        for i in range(size):
            pivot = self.gram[i][i] - sum(
                lower[i][k] ** 2 * diagonal[k] for k in range(i)
            )
            assert pivot > 0
            diagonal.append(pivot)
            for j in range(i + 1, size):
                lower[j][i] = (
                    self.gram[j][i] - sum(
                        lower[j][k] * lower[i][k] * diagonal[k]
                        for k in range(i)
                    )
                ) / pivot
        self.pivots = independent_rows(self.probes)
        self.probe_inverse = inverse(
            tuple(self.probes[index] for index in self.pivots)
        )
        self.riesz = tuple(
            apply(self.gram_inverse, probe) for probe in self.probes
        )
        assert all(
            sum(x * y for x, y in zip(probe, vector)) <= self.T2
            for probe, vector in zip(self.probes, self.riesz)
        )
        self.steps = tuple(
            tuple(value / (2 * self.T2) for value in vector)
            for vector in self.riesz
        )

    def rounded_profile(self, predictor, shift):
        return tuple(
            half_up(value)
            for value in apply(self.probes, difference(predictor, shift))
        )

    def search(self, B, center, shift, exclude_zero=False, node_cap=100000,
               mode="first"):
        if mode not in ("first", "enumerate", "optimize"):
            raise ValueError("Use mode first, enumerate, or optimize")
        B, center, shift = F(B), tuple(map(F, center)), tuple(map(F, shift))
        assert B >= 0 and node_cap >= 1
        depth = 4 * B * self.T2
        max_depth = depth.numerator // depth.denominator
        queue, seen = deque([(center, 0)]), {center}
        points = set()
        stats = dict(depth_bound=max_depth, tested=0,
                     nonintegral_profiles=0, inconsistent_profiles=0,
                     zero_rejections=0)

        def finish(status, point=None, at_depth=None):
            if mode != "first":
                complete = status != "CAP"
                ordered = tuple(sorted(points))
                values = {
                    found: energy(self.gram, difference(found, center))
                    for found in ordered
                }
                best = min(values.values(), default=None)
                return dict(
                    mode=mode,
                    status=("YES" if points else "NO") if complete else "CAP",
                    complete=complete, points=ordered, point_count=len(ordered),
                    minimum=best if complete else None,
                    best_energy_found=best,
                    minimum_certified=complete and bool(points),
                    minimizers=tuple(
                        found for found in ordered
                        if complete and values[found] == best
                    ),
                    stored_states=len(seen), **stats,
                )
            return dict(status=status, point=point, found_depth=at_depth,
                        stored_states=len(seen), **stats)

        while queue:
            predictor, level = queue.popleft()
            if stats["tested"] >= node_cap:
                return finish("CAP")
            stats["tested"] += 1
            profile = self.rounded_profile(predictor, shift)
            coordinates = apply(
                self.probe_inverse,
                tuple(profile[index] for index in self.pivots),
            )
            if any(value.denominator != 1 for value in coordinates):
                stats["nonintegral_profiles"] += 1
            elif apply(self.probes, coordinates) != profile:
                stats["inconsistent_profiles"] += 1
            else:
                point = tuple(x + y for x, y in zip(shift, coordinates))
                if exclude_zero and not any(point):
                    stats["zero_rejections"] += 1
                elif energy(self.gram, difference(point, center)) <= B:
                    if mode == "first":
                        return finish("YES", point, level)
                    points.add(point)
            if level == max_depth:
                continue
            for step in self.steps:
                for sign in (-1, 1):
                    child = tuple(
                        value + sign * update
                        for value, update in zip(predictor, step)
                    )
                    if child not in seen:
                        # Cap scheduling as well as testing, so memory is capped.
                        if len(seen) >= node_cap:
                            return finish("CAP")
                        seen.add(child)
                        queue.append((child, level + 1))
        return finish("NO")

    def check_mistake_path(self, point, B, center, shift):
        """Replay a successful reference path, including exact half-way ties."""
        predictor, point = tuple(map(F, center)), tuple(map(F, point))
        shift = tuple(map(F, shift))
        actual = apply(self.probes, difference(point, shift))
        assert all(value.denominator == 1 for value in actual)
        assert energy(self.gram, difference(point, predictor)) <= B
        limit = 4 * F(B) * self.T2
        max_depth = limit.numerator // limit.denominator
        ties = 0
        for level in range(max_depth + 1):
            profile = self.rounded_profile(predictor, shift)
            if profile == actual:
                return dict(steps=level, half_way_mistakes=ties)
            index = next(i for i in range(len(profile)) if profile[i] != actual[i])
            error = sum(
                x * y for x, y in zip(
                    self.probes[index], difference(point, predictor)
                )
            )
            assert abs(error) >= F(1, 2)
            ties += abs(error) == F(1, 2)
            sign = 1 if error > 0 else -1
            child = tuple(
                value + sign * update
                for value, update in zip(predictor, self.steps[index])
            )
            decrease = (
                energy(self.gram, difference(point, predictor))
                - energy(self.gram, difference(point, child))
            )
            assert decrease >= 1 / (4 * self.T2)
            predictor = child
        raise AssertionError("The bounded mistake path did not recover the profile")


def original_oracle(gram, B, center, shift, exclude_zero=False):
    """Enumerate a complete coordinate box, using Cauchy bounds from G^-1."""
    gram_inverse = inverse(gram)
    center, shift, B = tuple(map(F, center)), tuple(map(F, shift)), F(B)
    ranges = []
    for index, value in enumerate(difference(center, shift)):
        radius_squared = B * gram_inverse[index][index]
        radius = isqrt(radius_squared.numerator // radius_squared.denominator)
        radius += radius * radius < radius_squared
        floor_center = value.numerator // value.denominator
        ranges.append(range(floor_center - radius - 1,
                            floor_center + radius + 3))
    points = []
    for coordinates in product(*ranges):
        point = tuple(x + y for x, y in zip(shift, coordinates))
        if exclude_zero and not any(point):
            continue
        if energy(gram, difference(point, center)) <= B:
            points.append(point)
    return points


def orbit_instance(polynomial, shear, probe_scale=1):
    """An actual ideal F*Z^n with a sheared basis and negacyclic scalar action."""
    size = len(polynomial)
    shift = tuple(
        tuple(int(i == j + 1) - int(i == 0 and j == size - 1)
              for j in range(size))
        for i in range(size)
    )
    multiplication = tuple(
        tuple(polynomial[(i - j) % size] * (1 if i >= j else -1)
              for j in range(size))
        for i in range(size)
    )
    basis = multiply(multiplication, shear)
    gram = multiply(transpose(basis), basis)
    action = multiply(inverse(shear), multiply(shift, shear))
    assert all(value.denominator == 1 for row in action for value in row)
    assert multiply(transpose(action), multiply(gram, action)) == gram
    probe = tuple(probe_scale * value for value in basis[0])
    probes, original = [], probe
    for _ in range(size):
        probes.append(probe)
        probe = apply(transpose(action), probe)
    assert probe == tuple(-value for value in original)
    return gram, tuple(probes), F(probe_scale * probe_scale)


def encode(value):
    if isinstance(value, F):
        return value.numerator if value.denominator == 1 else str(value)
    raise TypeError(type(value).__name__)


def certified_unit_projection(basis):
    """Certify the even projection is the full coefficient Z-module.

    These fixtures have signed coordinate columns, so scanning them gives
    an integer right inverse directly. General modules require HNF instead.
    """
    size = len(basis)
    projection = tuple(basis[i] for i in range(0, size, 2))
    child_size = len(projection)
    assert all(F(value).denominator == 1
               for row in projection for value in row)
    right_inverse = [[0] * child_size for _ in range(size)]
    for axis in range(child_size):
        unit = tuple(int(i == axis) for i in range(child_size))
        found = False
        for column, vector in enumerate(zip(*projection)):
            for sign in (-1, 1):
                if tuple(sign * value for value in vector) == unit:
                    right_inverse[column][axis] = sign
                    found = True
                    break
            if found:
                break
        assert found, "This focused projection certificate is unavailable"
    right_inverse = tuple(map(tuple, right_inverse))
    identity = tuple(tuple(int(i == j) for j in range(child_size))
                     for i in range(child_size))
    assert multiply(projection, right_inverse) == identity
    return identity, dict(even_projection=projection,
                          integer_right_inverse=right_inverse)


def decoder_from_child_frame(basis, child_frame):
    """Derive all parent probes from a computed even-child dual vector."""
    size = len(basis)
    assert len(child_frame) == size // 2
    embedded = tuple(child_frame[i // 2] if i % 2 == 0 else F(0)
                     for i in range(size))
    scalar = tuple(
        tuple(int(i == j + 1) - int(i == 0 and j == size - 1)
              for j in range(size))
        for i in range(size)
    )
    gram = multiply(transpose(basis), basis)
    action = multiply(inverse(basis), multiply(scalar, basis))
    assert all(value.denominator == 1 for row in action for value in row)
    assert multiply(transpose(action), multiply(gram, action)) == gram
    probe = apply(transpose(basis), embedded)
    first, probes = probe, []
    for _ in range(size):
        probes.append(probe)
        probe = apply(transpose(action), probe)
    assert probe == tuple(-value for value in first)
    T2 = sum(value * value for value in embedded)
    return PairingSearch(gram, probes, T2)


def input_only_chain(polynomial, failure_budget, success_budget,
                     complete_success=True):
    """A degree-four input-only chain, with explicit projection certificates."""
    size = len(polynomial)
    assert size == 4
    basis = tuple(
        tuple(polynomial[(i - j) % size] * (1 if i >= j else -1)
              for j in range(size))
        for i in range(size)
    )
    projection, root_certificate = certified_unit_projection(basis)
    child_basis = transpose(inverse(projection))
    projection, child_certificate = certified_unit_projection(child_basis)
    leaf_basis = transpose(inverse(projection))
    assert leaf_basis == ((1,),)
    # Rank-one degree-one SVP is direct; no dual frame enters the input.
    leaf_frame = apply(leaf_basis, (1,))
    tau_leaf = sum(value * value for value in leaf_frame)
    child = decoder_from_child_frame(child_basis, leaf_frame)
    child_result = child.search(
        1 / tau_leaf, (0, 0), (0, 0), True, mode="optimize"
    )
    child_oracle = original_oracle(
        child.gram, 1 / tau_leaf, (0, 0), (0, 0), True
    )
    assert child_result["complete"]
    assert set(child_result["points"]) == set(child_oracle)
    child_frame = apply(child_basis, child_result["minimizers"][0])
    if next(value for value in child_frame if value) < 0:
        child_frame = tuple(-value for value in child_frame)
    tau_child = child_result["minimum"]
    root = decoder_from_child_frame(basis, child_frame)
    failure_radius = F(failure_budget) / tau_child
    failed = root.search(
        failure_radius, (0,) * size, (0,) * size, True, mode="optimize"
    )
    if not failed["complete"]:
        return dict(status="CAP", failed_edge=failed)
    assert failed["status"] == "NO"
    assert not original_oracle(
        root.gram, failure_radius, (0,) * size, (0,) * size, True
    )
    success_radius = F(success_budget) / tau_child
    success = root.search(
        success_radius, (0,) * size, (0,) * size, True,
        mode="optimize" if complete_success else "first",
    )
    assert success["status"] == "YES"
    oracle = original_oracle(
        root.gram, success_radius, (0,) * size, (0,) * size, True
    )
    if complete_success:
        assert success["complete"] and set(success["points"]) == set(oracle)
        minimum = success["minimum"]
        witness = success["minimizers"][0]
        certificate = "complete bounded ball"
    else:
        witness = success["point"]
        minimum = energy(root.gram, witness)
        # Integrality plus the completed preceding integer ball certifies
        # the optimum, without a much larger all-output search at this radius.
        assert all(value.denominator == 1 for row in root.gram for value in row)
        assert failure_radius.denominator == 1
        assert minimum == failure_radius + 1 == success_radius
        certificate = "complete lower integer ball plus boundary witness"
    assert minimum == min(energy(root.gram, point) for point in oracle)
    gamma = max(minimum * tau_child, tau_child * tau_leaf)
    assert failure_budget < gamma <= success_budget
    return dict(
        status="SOLVED", input_polynomial=polynomial,
        projection_certificates=(root_certificate, child_certificate),
        leaf_frame=leaf_frame, child_frame=child_frame,
        frame_radii=(minimum, tau_child, tau_leaf), Gamma=gamma,
        lower_budget=dict(
            K=failure_budget, status="EDGE_FAILURE",
            bounded_ball_status=failed["status"], complete=True,
            tested=failed["tested"],
            meaning="cost condition fails at this edge; not a global SVP NO",
        ),
        upper_budget=dict(
            K=success_budget, status="SOLVED", minimum=minimum,
            optimization_certificate=certificate, witness=witness,
            oracle_points=len(oracle), tested=success["tested"],
            whole_success_ball_completed=complete_success,
        ),
        probe_advice_supplied=False,
    )


def main(include_index17=False):
    shear = ((1, 2), (0, 1))
    identity_four = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
    base = orbit_instance((1, 0), shear)
    nonunimodular = orbit_instance((1, 0), shear, probe_scale=2)
    redundant = (base[0], base[1] + nonunimodular[1], F(4))
    fractional_bound = (
        tuple(tuple(4 * value for value in row) for row in base[0]),
        base[1],
        F(1, 4),
    )
    principal = orbit_instance((2, 1, 0, 0), identity_four)
    cases = (
        ("nonorthogonal_nonzero", base, 1, (0, 0), (0, 0), True),
        ("principal_index_17", principal, 5, (0,) * 4, (0,) * 4, True),
        ("nonunimodular_probes", nonunimodular, 1, (0, 0), (0, 0), True),
        ("redundant_joint_probes", redundant, 1, (0, 0), (0, 0), True),
        ("fractional_norm_bound", fractional_bound, 3, (0, 0), (0, 0), True),
        ("rounding_tie", base, F(1, 4), (0, 0), (F(1, 2), 0), False),
        ("affine_nonzero_center", base, F(1, 2), (F(5, 7), F(2, 5)),
         (F(1, 3), F(-1, 2)), False),
        ("empty_affine", base, F(1, 4), (0, 0), (F(1, 2), F(1, 2)), False),
        ("empty_nonzero_ideal", orbit_instance((2, 1), shear),
         4, (0, 0), (0, 0), True),
    )
    records = []
    for name, (gram, probes, T2), B, center, affine, nonzero in cases:
        decoder = PairingSearch(gram, probes, T2)
        expected = original_oracle(gram, B, center, affine, nonzero)
        result = decoder.search(B, center, affine, nonzero)
        assert result["status"] == ("YES" if expected else "NO")
        if expected:
            assert result["point"] in expected
            path = decoder.check_mistake_path(expected[0], B, center, affine)
        else:
            path = None
        if name == "nonunimodular_probes":
            assert result["nonintegral_profiles"] > 0
        if name == "redundant_joint_probes":
            assert result["inconsistent_profiles"] > 0
        if name == "rounding_tie":
            assert len(expected) == 2 and path["half_way_mistakes"] > 0
        complete_summary = None
        if len(gram) == 2:
            enumerated = decoder.search(
                B, center, affine, nonzero, mode="enumerate"
            )
            optimized = decoder.search(
                B, center, affine, nonzero, mode="optimize"
            )
            expected_set = set(expected)
            expected_minimum = min(
                (energy(gram, difference(point, center)) for point in expected),
                default=None,
            )
            expected_minimizers = {
                point for point in expected
                if energy(gram, difference(point, center)) == expected_minimum
            }
            for full in (enumerated, optimized):
                assert full["complete"]
                assert full["status"] == ("YES" if expected else "NO")
                assert set(full["points"]) == expected_set
                assert full["minimum"] == expected_minimum
                assert set(full["minimizers"]) == expected_minimizers
                assert full["minimum_certified"] == bool(expected)
            complete_summary = dict(
                point_count=enumerated["point_count"],
                minimum=optimized["minimum"],
                minimizer_count=len(optimized["minimizers"]),
                tested=enumerated["tested"],
            )
        records.append(dict(name=name, oracle_points=len(expected),
                            T2=T2, reference_path=path,
                            complete_enumeration=complete_summary, **result))
    decoder = PairingSearch(*nonunimodular)
    capped = decoder.search(1, (0, 0), (0, 0), True, node_cap=1)
    assert capped["status"] == "CAP"
    # A larger ball contains different energy shells, so optimizing its full
    # output must select the actual minimum rather than its first arbitrary hit.
    decoder = PairingSearch(*base)
    expanded = decoder.search(2, (0, 0), (0, 0), True, mode="optimize")
    expected = original_oracle(base[0], 2, (0, 0), (0, 0), True)
    assert expanded["complete"] and set(expanded["points"]) == set(expected)
    assert expanded["point_count"] == 8 and expanded["minimum"] == 1
    assert len(expanded["minimizers"]) == 4
    # Even a capped run that already found a valid point must not certify
    # that its ball is complete or its current best is optimal.
    partial = decoder.search(
        1, (0, 0), (0, 0), False, node_cap=1, mode="optimize"
    )
    assert partial["status"] == "CAP" and not partial["complete"]
    assert partial["point_count"] == 1 and partial["best_energy_found"] == 0
    assert partial["minimum"] is None and not partial["minimum_certified"]
    chains = [input_only_chain((1, -1, 0, 0), 1, 2)]
    assert chains[0]["status"] == "SOLVED" and chains[0]["Gamma"] == 2
    if include_index17:
        chains.append(input_only_chain(
            (2, 1, 0, 0), 4, 5, complete_success=False
        ))
        assert chains[-1]["status"] == "SOLVED" and chains[-1]["Gamma"] == 5
    print(json.dumps(dict(all_checks_passed=True, cases=records,
                          expanded_ball=dict(
                              points=expanded["point_count"],
                              minimum=expanded["minimum"],
                              minimizers=len(expanded["minimizers"]),
                              tested=expanded["tested"],
                          ),
                          explicit_cap_check=capped,
                          partial_optimization_cap=partial,
                          input_only_chains=chains),
                     default=encode, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--index17-chain", action="store_true",
                        help="also replay the larger degree-four index-17 chain")
    main(parser.parse_args().index17_chain)
