"""Exact binary-lattice slicing for two entire native lanes.

The first short carrier measurement is an unknown integer. Starting with
its full affordable interval, each new congruence adds one measured integer.
The exact least physical energy is a binary quadratic on the resulting
affine lattice. Gauss reduction enumerates parallel lines intersecting the
energy ellipse. No fixed residue, wrap vectors or physical support are input.
"""

import json
from collections import Counter
from fractions import Fraction
from functools import cache
from math import isqrt, lcm

from native_full_lane_join import energy, integer_ball, kernel_incumbent, orbit_carrier
from native_interval_inverse import dot, nearest_integer
from native_interval_progressions import centered, integral_offsets, least_index


def quadratic_range(aa, ab, cc):
    """Integer x solving aa*x^2+2*ab*x+cc <= 0, with aa positive."""
    aa, ab, cc = map(Fraction, (aa, ab, cc))
    assert aa > 0
    den = lcm(aa.denominator, ab.denominator, cc.denominator)
    a, b, c = (int(x * den) for x in (aa, ab, cc))
    disc = b * b - a * c
    if disc < 0:
        return None
    root = isqrt(disc)
    lo, hi = -((b + root) // a), (root - b) // a
    return (lo, hi) if lo <= hi else None


def gauss_basis(p, s, aa, reading_slope, norm):
    """Reduce the two vectors (1,s),(0,p) in the physical quadratic."""

    def inner(u, v):
        return (
            aa * u[0] * v[0]
            + ((u[1] - reading_slope * u[0]) * (v[1] - reading_slope * v[0])) / norm
        )

    u, v = (1, s), (0, p)
    while True:
        if inner(v, v) < inner(u, u):
            u, v = v, u
        size, cross = inner(u, u), inner(u, v)
        if abs(2 * cross) <= size:
            break
        q = nearest_integer(cross / size)
        v = tuple(a - q * b for a, b in zip(v, u))
    assert abs(u[0] * v[1] - u[1] * v[0]) == p
    return u, v, inner(u, u), inner(u, v), inner(v, v)


def restrict_affine(x, slope, upper, lo, hi):
    """Restrict integer a in [lo,hi] by 0<=x+a*slope<=upper."""
    if slope > 0:
        lo = max(lo, -(x // slope))
        hi = min(hi, (upper - x) // slope)
    elif slope < 0:
        lo = max(lo, -((upper - x) // -slope))
        hi = min(hi, x // -slope)
    elif not 0 <= x <= upper:
        return None
    return (lo, hi) if lo <= hi else None


def row_schedule(n, p, omega):
    weights = tuple(pow(omega, i, p) for i in range(n))
    orbit = orbit_carrier(p, weights[::2])
    schedule = []
    for short in orbit:
        for parity in (0, 1):
            row = tuple(short[i // 2] if i % 2 == parity else 0 for i in range(n))
            mult = short[0] * pow(weights[parity], -1, p) % p
            sign = 1 if parity == 0 else -1
            relative = sign * mult * pow(orbit[0][0], -1, p) % p
            schedule.append((row, relative))
    return weights, schedule


def precompute_residuals(schedule):
    pre = []
    for row, relative in schedule:
        residual = list(map(Fraction, row))
        for previous, norm in pre:
            coeff = dot(row, previous) / norm
            residual = [a - coeff * b for a, b in zip(residual, previous)]
        norm = energy(residual)
        assert norm > 0
        pre.append((residual, norm))
    return [
        (row, rel, tuple(x / norm for x in residual), norm)
        for (row, rel), (residual, norm) in zip(schedule, pre)
    ]


def leaf(base, step, last, weights, p, bound, stats, minima):
    den = lcm(*(v.denominator for v in (*base, *step)))
    a = tuple(int(x * den) for x in base)
    b = tuple(int(x * den) for x in step)
    solution = integral_offsets(a, b, den)
    if solution is None:
        return bound
    offset, period = solution
    if offset > last:
        return bound
    start = tuple((x + offset * y) // den for x, y in zip(a, b))
    change = tuple(period * y // den for y in b)
    count = 1 + (last - offset) // period
    assert dot(start, weights) % p == 0
    if count > 1:
        assert dot(change, weights) % p == 0
    stats["integral_leaf_progressions"] += 1
    stats["affordable_integer_offsets"] += count
    pos = least_index(start, change, count)
    for j in range(max(0, pos - 1), min(count, pos + 2)):
        f = tuple(x + j * y for x, y in zip(start, change))
        stats["verified_physical_words"] += 1
        q = energy(f)
        if 0 < q <= bound:
            if q < bound:
                minima.clear()
            bound = q
            minima.add(f)
    return bound


def slice_search(n, p, omega, cap, second_row_factor=1):
    weights, schedule = row_schedule(n, p, omega)
    if second_row_factor != 1:
        if second_row_factor <= 0 or second_row_factor % p == 0:
            raise ValueError("the row scale must be positive and a unit modulo p")
        row, scale = schedule[1]
        schedule[1] = (
            tuple(x * second_row_factor for x in row),
            scale * second_row_factor % p,
        )
    rows = precompute_residuals(schedule)
    _, _, first_dual, norm = rows[0]
    width = isqrt(int(cap * norm))
    minima = set()
    stats = Counter()
    best = cap

    @cache
    def direction_data(depth, t1, step):
        # A fixed-parameter shortcut resets this state independently of history.
        # All children of every other Gauss step inherit the same direction.
        row, mult, dual, norm = rows[depth]
        drift = dot(row, step)
        s = centered(mult * t1, p)
        u, v, A, D, C = gauss_basis(p, s, energy(step), drift, norm)
        du, dv = u[1] - drift * u[0], v[1] - drift * v[0]
        newstep = tuple(u[0] * a + d * du for a, d in zip(step, dual))
        stats["gauss_reductions"] += 1
        return u, v, A, D, C, du, dv, newstep

    def visit(depth, t0, t1, base, step, last):
        nonlocal best
        stats["nodes"] += 1
        if depth == len(rows):
            best = leaf(base, step, last, weights, p, best, stats, minima)
            return
        row, mult, dual, norm = rows[depth]
        pred = dot(row, base)
        c = centered(mult * t0, p)
        displacement = c - pred
        cc = energy(base)
        if last == 0:
            interval = quadratic_range(
                Fraction(p * p, norm),
                p * displacement / norm,
                cc + displacement * displacement / norm - best,
            )
            stats["fixed_parameter_rows"] += 1
            if interval:
                lo, hi = interval
                newbase = tuple(
                    x + v * (displacement + p * lo) for x, v in zip(base, dual)
                )
                newstep = tuple(v * p for v in dual)
                stats["vertical_segments"] += 1
                stats["varying_vertical_segments"] += hi > lo
                stats["varying_fixed_parameter_fibers"] += hi > lo
                visit(depth + 1, t0, 0, newbase, newstep, hi - lo)
            return
        ab = dot(base, step)
        u, v, A, D, C, du, dv, newstep = direction_data(depth, t1, step)
        e = ab * u[0] + displacement * du / norm
        f = ab * v[0] + displacement * dv / norm
        const = cc + displacement * displacement / norm
        outer = quadratic_range(C - D * D / A, f - D * e / A, const - e * e / A - best)
        stats["ellipse_queries"] += 1
        if outer is None:
            return
        for k in range(outer[0], outer[1] + 1):
            stats["outer_lines_tested"] += 1
            section = quadratic_range(
                A, e + D * k, C * k * k + 2 * f * k + const - best
            )
            if section is None:
                continue
            restricted = restrict_affine(v[0] * k, u[0], last, *section)
            if restricted is None:
                continue
            lo, hi = restricted
            z = v[0] * k + u[0] * lo
            residual = displacement + dv * k + du * lo
            newbase = tuple(
                x + z * y + d * residual for x, y, d in zip(base, step, dual)
            )
            stats["retained_segments"] += 1
            if u[0] == 0:
                stats["vertical_segments"] += 1
                stats["varying_vertical_segments"] += hi > lo
                stats["varying_gauss_vertical_fibers"] += hi > lo
            visit(depth + 1, t0 + t1 * z, t1 * u[0], newbase, newstep, hi - lo)

    base = tuple(-width * v for v in first_dual)
    visit(1, -width, 1, base, first_dual, 2 * width)
    assert stats["gauss_reductions"] <= n * (n - 1) // 2
    return minima, dict(stats)


def replay(n, p, omega, incremental):
    assert pow(omega, n, p) == p - 1
    weights = tuple(pow(omega, i, p) for i in range(n))
    if incremental:
        assert 2**n > p
        caps = range(1, n + 1)
    else:
        caps = (energy(kernel_incumbent(p, weights)),)
    stages = []
    total = Counter()
    for cap in caps:
        minima, work = slice_search(n, p, omega, cap)
        total.update(work)
        stages.append({"bound": cap, "minima_found": len(minima), **work})
        if minima:
            break
    assert minima
    minimum = min(energy(f) for f in minima)
    brute = {f for f in integer_ball(n, minimum) if any(f) and dot(weights, f) % p == 0}
    assert brute == minima
    return {
        "n": n,
        "p": p,
        "root": omega,
        "minimum": minimum,
        "number_of_minima": len(minima),
        "witness": min(minima),
        "total": dict(total),
        "stages": stages,
    }


def vertical_control(n, p, omega, cap, second_row_factor, required_counter):
    """Exercise both ways to acquire multiple readings over one old parameter."""
    minima, records = slice_search(n, p, omega, cap, second_row_factor)
    assert records[required_counter] > 0
    minimum = min(energy(f) for f in minima)
    weights = tuple(pow(omega, i, p) for i in range(n))
    exact = {f for f in integer_ball(n, minimum) if any(f) and dot(weights, f) % p == 0}
    assert minima == exact
    return {
        "n": n,
        "p": p,
        "root": omega,
        "initial_cap": cap,
        "second_row_factor": second_row_factor,
        "minimum": minimum,
        "number_of_minima": len(minima),
        "work": records,
    }


if __name__ == "__main__":
    print(
        json.dumps(
            {
                "quartic": replay(8, 3217, 279, False),
                "octic": replay(16, 1153, 194, True),
                "fixed_parameter_vertical_control": vertical_control(
                    8, 17, 3, 24, 1, "varying_fixed_parameter_fibers"
                ),
                # Scaling one row by a p-unit leaves the exact native test
                # unchanged, and produces a genuinely vertical Gauss direction.
                "gauss_vertical_control": vertical_control(
                    4, 17, 2, 5, 16, "varying_gauss_vertical_fibers"
                ),
            },
            indent=2,
        )
    )
