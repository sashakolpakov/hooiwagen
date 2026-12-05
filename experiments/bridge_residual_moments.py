"""Recover small residual supports from exact boundary range aggregates."""

import argparse
from collections import Counter, defaultdict
from math import isqrt

from affine_carry_geometry import (
    AngularIndex,
    CarryKernel,
    boundary_boxes,
    boundary_ranges,
)
from congruence_dither_anchors import SplitBall, dot, energy, native_rows
from flint import fmpq_mat, fmpq_poly
from guarded_carry_moments import shift, translation
from snapped_halfspace_histograms import SnappedHistogram, digit_graph
from threshold_contact_join import contact_join


def translated_residual(moments, constant):
    signed = tuple(-m if j % 2 else m for j, m in enumerate(moments))
    return shift(signed, translation(constant, len(moments) - 1))


def support(moments, cap):
    if not moments[0]:
        return ()
    hankel = fmpq_mat(
        [[moments[i + j] for j in range(cap + 1)] for i in range(cap + 1)]
    )
    rank = hankel.rank()
    if rank > cap:
        return None
    system = fmpq_mat([[moments[i + j] for j in range(rank)] for i in range(rank)])
    tail = fmpq_mat([[-moments[i + rank]] for i in range(rank)])
    coefficients = system.solve(tail)
    annihilator = fmpq_poly([coefficients[j, 0] for j in range(rank)] + [1])
    assert sum(c * moments[j] for j, c in enumerate(annihilator**2)) == 0
    roots = annihilator.roots()
    assert len(roots) == rank and all(z.q == 1 and m == 1 for z, m in roots)
    return tuple(sorted(int(z.p) for z, _ in roots))


def residual_windows(box, constant, native_modulus):
    low, high = max(box.low, box.keys[0]), min(box.high, box.keys[-1])
    if low > high:
        return
    if native_modulus is None:
        yield low, high, constant
        return
    first, last = (
        (constant - high) // native_modulus,
        (constant - low) // native_modulus,
    )
    for carry in range(first, last + 1):
        center = constant - carry * native_modulus
        yield max(low, center - native_modulus + 1), min(high, center), center


def aggregate(
    bridge,
    forward,
    backward,
    target,
    modulus,
    partition,
    cap,
    angular,
    native_modulus=None,
):
    assert modulus % partition == 0
    fine = defaultdict(lambda: [0] * (2 * cap + 1))
    stats = Counter()
    for box in boundary_boxes(
        bridge, forward, backward, target, modulus, stats, angular, 2 * cap
    ):
        u, a = box.front
        remaining = box.end[0] - u[0]
        for low, high, constant in residual_windows(box, target - a, native_modulus):
            stats["moment_rectangles"] += 1
            moments = box.angular_index.moments(low, high, box.center, box.radius)
            if not moments[0]:
                continue
            bucket = remaining, (constant - box.keys[0]) % partition
            values = translated_residual(moments, constant)
            for j, value in enumerate(values):
                fine[bucket][j] += value
    stats["pairs_reported"] = 0
    stats["pairs_aggregated"] = sum(values[0] for values in fine.values())
    return fine, stats


def coarsen(fine, partition):
    moments = {}
    for (energy_left, r), values in fine.items():
        key = energy_left, r % partition
        if key not in moments:
            moments[key] = values.copy()
        else:
            for j, value in enumerate(values):
                moments[key][j] += value
    return moments


def fit_partitions(finest, cap):
    trials = []
    for partition in (1, 4, 16, 64, 256):
        merged = coarsen(finest, partition)
        supports = {key: support(m, cap) for key, m in merged.items()}
        failures = sum(row is None for row in supports.values())
        trials.append((partition, len(merged), failures))
        if not failures:
            return supports, trials
    raise AssertionError("diagnostic rank cap did not close all residual buckets")


def replay_synthetic():
    size, cap = 4096, 16
    index = AngularIndex(tuple(range(size)), 0, 1, 2 * cap)
    moments = [0] * (2 * cap + 1)
    for a in range(size):
        constant = size - 1 - a
        local = index.moments(constant - cap + 1, constant, 0, 0)
        for j, value in enumerate(translated_residual(local, constant)):
            moments[j] += value
    expected = [sum((size - t) * t**j for t in range(cap)) for j in range(2 * cap + 1)]
    assert moments == expected and support(moments, cap) == tuple(range(cap))
    assert support(moments, cap - 1) is None
    print(
        f"synthetic boxes={size} pairs_aggregated={moments[0]} residuals={cap} pairs_reported=0"
    )


def reconstruct(kernel, bridge, forward, backward, target, targets, node_cap):
    transitions = [
        {(u, digit): v for u, moves in layer.items() for v, digit, _ in moves}
        for layer in bridge
    ]
    left_vertices = defaultdict(list)
    for (u, a), value in forward.items():
        left_vertices[u].append((a, value))
    count, witness, stats = 0, None, Counter()
    for gap_energy, residuals in sorted(targets.items()):
        for score in residuals:
            words, measured = kernel.solve(score, gap_energy, node_cap)
            stats["named_residuals"] += 1
            stats["geometry_nodes"] += measured["nodes"]
            stats["geometry_refused"] += not measured["complete"]
            for word in words:
                if energy(word) != gap_energy:
                    continue
                for u, scores in left_vertices.items():
                    v = u
                    for digit, layer in zip(word, transitions, strict=True):
                        v = layer.get((v, digit))
                        if v is None:
                            break
                    if v is None:
                        continue
                    for a, (lc, prefix) in scores:
                        stats["right_key_probes"] += 1
                        mate = backward.get((v, target - a - score))
                        if mate is not None:
                            count += lc * mate[0]
                            witness = prefix + word + mate[1][::-1]
    return (None if stats["geometry_refused"] else count), witness, stats


def replay_native():
    p, omega, n = 4166689, 3129791, 16
    powers = [pow(omega, i, p) for i in range(n)]
    raw = [(a + p // 2) % p - p // 2 for a in powers]
    grade = min(map(energy, native_rows(p, powers))) - 1
    radius = isqrt(grade)
    graph, sink = digit_graph(
        raw, grade, 1, 0, 0, 0, [(1,)] + [tuple(range(-radius, radius + 1))] * (n - 1)
    )
    tape = SnappedHistogram(graph, sink, 1, 256)
    stats = {}

    def finish(middle, left, right, target):
        depth = len(next(iter(left.values()))[1])
        kernel = CarryKernel(raw[depth : depth + len(middle)])
        q = kernel.squares[-1]
        slope = dot(kernel.lift, kernel.orthogonal[-1]) / q
        angular = slope.numerator, slope.denominator * kernel.divisor, q, kernel.divisor
        degree = 8
        finest, metrics = aggregate(
            middle, left, right, target, 8192, 256, degree, angular
        )
        supports, trials = fit_partitions(finest, degree)
        targets = defaultdict(list)
        for (e, _), roots in supports.items():
            targets[e].extend(roots)
        assert all(len(set(items)) == len(items) for items in targets.values())
        result, witness, geometry_stats = reconstruct(
            kernel, middle, left, right, target, targets, 32
        )

        field_moments, field_stats = aggregate(
            middle, left, right, target, 8192, 256, degree, angular, native_modulus=p
        )
        field, field_trials = fit_partitions(field_moments, degree)
        field_support = defaultdict(set)
        for (e, _), roots in field.items():
            field_support[e].update(roots)
        assert field_support == {
            e: {x % p for x in residuals} for e, residuals in targets.items()
        }
        assert metrics["pairs_aggregated"] == field_stats["pairs_aggregated"]

        # Literal comparison runs only after the aggregate calculation and recovery.
        audit = defaultdict(set)
        literal_stats = Counter()
        for (v, a), (w, b) in boundary_ranges(
            middle, left, right, target, 8192, literal_stats, angular
        ):
            audit[w[0] - v[0]].add(target - a - b)
        assert {e: set(z) for e, z in targets.items()} == audit
        assert metrics["pairs_aggregated"] == literal_stats["pairs"]
        stats.update(metrics)
        stats.update(geometry_stats)
        stats["rank_trials"] = trials
        stats["field_moment_rectangles"] = field_stats["moment_rectangles"]
        stats["field_rank_trials"] = field_trials
        stats["field_residuals"] = sum(map(len, field_support.values()))
        return result, witness, {}

    count, word, _ = contact_join(tape, 0, 250, 256, finish_gap=finish)
    assert count == 1 and energy(word) == grade and dot(raw, word) == 0
    assert dot(powers, word) % p == 0
    audit = [
        x
        for x in SplitBall(p, powers, grade).fiber(0, grade)
        if energy(x) == grade and x[0] == 1 and dot(raw, x) == 0
    ]
    assert audit == [word]
    print(f"native p={p} grade={grade} count={count} stats={stats}")
    print(f"  verified_word={word}")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    replay_synthetic()
    replay_native()
