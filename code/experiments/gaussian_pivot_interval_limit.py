"""Finite fixed-chart lower bound for separate interval and moment counts."""

import itertools
from collections import Counter
from math import isqrt


def centered(value, p):
    return (value + p // 2) % p - p // 2


def orbit_tag(value, group, p):
    return min(multiplier * value % p for multiplier in group)


def short_step(s, g, p, size):
    group = (1, g, p - 1, -g % p)
    rows = (
        [(1, j, 0) for j in range(size)]
        + [(-1, -j, 2) for j in range(size)]
        + [(g, g, 0), (-g, -g, 2)]
    )
    forbidden = {0}
    for a, (u, v, w) in enumerate(rows):
        for b, (x, y, z) in enumerate(rows[:a]):
            if (a, b) == (2 * size, 1):
                continue
            for factor in group:
                if (u - factor * x) % p:
                    continue
                slope = (v - factor * y) % p
                shift = s * (w - factor * z) % p
                if slope:
                    forbidden.add(-shift * pow(slope, -1, p) % p)
                else:
                    assert shift != 0
    radius = 4 * (isqrt(p) + 1)
    candidates = (
        d
        for d in range(-radius, radius + 1)
        if d % p not in forbidden and abs(centered(g * d, p)) <= radius
    )
    return min(candidates, key=lambda d: (abs(d) + abs(centered(g * d, p)), abs(d), d))


def possible_endpoints(first, second, step):
    if second - first != step:
        return None
    lo, hi = sorted((first, second))
    return lo + 1, hi + 1


def pack_and_check(p, n, omega, pivot, degree):
    i = pow(omega, n // 2, p)
    g = -i % p
    assert g * g % p == p - 1
    s = pivot * pow(1 + i, -1, p) % p
    assert s
    size = 1 << degree
    d = short_step(s, g, p, size)
    group = (1, g, p - 1, -g % p)
    gauges = (1, g)
    used = [{}, {}]
    used_orbits = {orbit_tag(s, group, p)}
    gadgets = []
    for r in range(1, p):
        u = tuple((r + j * d) % p for j in range(size))
        v = tuple((2 * s - label) % p for label in u)
        w = g * u[1] % p
        z = (2 * s - w) % p
        values = u + v + (w, z)
        if not all(values) or s in values:
            continue
        orbits = {orbit_tag(x, group, p) for x in values}
        if len(orbits) != len(values) - 1 or orbits & used_orbits:
            continue

        pieces = []
        for t, gauge in enumerate(gauges):
            step = (size - 1) * centered(gauge * d, p)
            for ordered, signed_step in ((u, step), (v, -step)):
                first, last = gauge * ordered[0] % p, gauge * ordered[-1] % p
                interval = possible_endpoints(first, last, signed_step)
                if interval is None or any(
                    endpoint in used[t] for endpoint in range(*interval)
                ):
                    break
                pieces.append((t, interval))
            else:
                continue
            break
        if len(pieces) != 4:
            continue

        index = len(gadgets)
        for t, interval in pieces:
            for endpoint in range(*interval):
                assert used[t].get(endpoint, index) == index
                used[t][endpoint] = index
        before = {
            x for j in range(size) if j.bit_count() % 2 == 0 for x in (u[j], v[j])
        }
        after = {x for j in range(size) if j.bit_count() % 2 == 1 for x in (u[j], v[j])}
        assert len(before) == len(after) == size
        gadgets.append((before, after, w, z))
        used_orbits.update(orbits)

    baseline = {s}
    for before, _, w, z in gadgets:
        baseline.update(before | {w, z})
    assert {(2 * s - label) % p for label in baseline} == baseline
    assert baseline.isdisjoint(g * x % p for x in baseline)

    # Compare all affected endpoint thresholds and moment degrees in both views.
    monitored = [Counter(), Counter()]
    for j, (before, after, w, _) in enumerate(gadgets):
        changed = (baseline - before) | after
        assert len(changed) == len(baseline)
        assert {(2 * s - label) % p for label in changed} == changed
        assert changed & {g * x % p for x in changed} == {w}
        for t, gauge in enumerate(gauges):
            removed = tuple(gauge * x % p for x in before)
            admitted = tuple(gauge * x % p for x in after)
            starts = sorted(removed + admitted)
            for power in range(degree):
                assert sum(x**power for x in removed) == sum(x**power for x in admitted)
            for lo, hi in itertools.pairwise(starts):
                boundary = lo + 1
                if any(
                    sum(x**power for x in admitted if x < boundary)
                    != sum(x**power for x in removed if x < boundary)
                    for power in range(degree)
                ):
                    for endpoint in range(lo + 1, hi + 1):
                        assert used[t][endpoint] == j
                        monitored[t][endpoint] += 1
    assert all(max(row.values()) == 1 for row in monitored)
    print(
        f"p={p} n={n} omega={omega} g={g} shift={s} pivot={pivot} d={d} "
        f"center_gd={centered(g * d, p)} degree<{degree}"
    )
    print(
        f"gadgets={len(gadgets)} labels={len(baseline)} unique_live_per_toggle=1 "
        f"monitored_boundaries={[len(row) for row in monitored]} "
        f"max_gadgets_per_endpoint={[max(row.values()) for row in monitored]}"
    )


if __name__ == "__main__":
    prime, n, primitive = 65_537, 16, 3
    assert all(prime % d for d in range(2, isqrt(prime) + 1))
    omega = pow(primitive, (prime - 1) // (2 * n), prime)
    assert pow(omega, n, prime) == prime - 1
    for degree in (1, 2, 3):
        pack_and_check(prime, n, omega, pivot=1, degree=degree)
