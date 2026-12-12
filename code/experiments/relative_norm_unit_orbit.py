"""Acquire mixed targets from the local circular-unit orbit of a lower-prime anchor.

Requires python-flint. The full low orbit is explicitly charged. Each high
fiber is passed to the relative norm decoder by a binary affine basis.
"""
import argparse
import json
from functools import lru_cache

from flint import fmpz, fmpz_poly

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from native_support_sphere import sphere
from relative_norm_digits import decode, relative_norm, uniformizer_tests


@lru_cache(maxsize=None)
def modulus(m):
    return fmpz_poly([1] + [0] * (m - 1) + [1])


def times(left, right):
    m = len(left)
    product = fmpz_poly(list(left)) * fmpz_poly(list(right)) % modulus(m)
    return tuple(int(product[i]) % 8 for i in range(m))


def circular_units(m):
    """Y and (1-Y^k)/(1-Y) generate each odd ratio by taking a quotient."""
    units = {(0, 1) + (0,) * (m - 2)}
    word = [0] * m
    for power in range(2 * m - 1):
        word[power % m] += 1 if power < m else -1
        if power > 0 and power % 2 == 0:
            units.add(tuple(x % 8 for x in word))
    return sorted(units)


def valuation(word):
    """Valuation at 1-Y, truncated at v(8)=3m."""
    coeff = list(word)
    for depth in range(3 * len(coeff)):
        twice = coeff[0] - sum(coeff[1:])
        if twice % 2:
            return depth
        quotient = [twice // 2]
        for x in coeff[1:]:
            quotient.append(quotient[-1] + x)
        coeff = quotient
    return 3 * len(coeff)


def group_filtration(generators, m):
    """One pivot in each occupied binary quotient of the unit group."""
    one = (1,) + (0,) * (m - 1)

    @lru_cache(maxsize=None)
    def level(u):
        return valuation(tuple(a - b for a, b in zip(u, one)))

    active = set(generators) - {one}
    pivots = []
    while active:
        pivot = min(active, key=lambda u: (level(u), u))
        j = level(pivot)
        assert 1 <= j < 3 * m
        pivots.append((j, pivot))
        active.remove(pivot)
        updated = {times(u, pivot) if level(u) == j else u for u in active}
        updated.add(times(pivot, pivot))
        active = updated - {one}
        assert all(level(u) > j for u in active)
    return pivots


def signed_rotations(row):
    word = tuple(row)
    for _ in range(2 * len(word)):
        yield word
        word = (-word[-1],) + word[:-1]


def minimum_prefix_weight(mask, cutoff, length):
    """Least physical Hamming weight in mask + (1+X)^cutoff modulo X^length+1."""
    costs = [(0, 1)] * length
    while length > 1:
        half = length // 2
        low_mask = (1 << half) - 1
        right = mask >> half
        xor = (mask & low_mask) ^ right
        pairs = zip(costs[:half], costs[half:], strict=True)
        if cutoff < half:
            costs = [(min(a[0] + b[0], a[1] + b[1]), min(a[0] + b[1], a[1] + b[0]))
                     for a, b in pairs]
            mask = xor
        else:
            merged = []
            for i, (a, b) in enumerate(pairs):
                bit = (xor >> i) & 1
                merged.append((a[bit] + b[0], a[1 ^ bit] + b[1]))
            costs = merged
            mask = right
            cutoff -= half
        length = half
    return costs[0][mask & 1] if cutoff else min(costs[0])


def affordable_low_keys(h8, low_pivots, bound, live_cap):
    """Keep exactly the reachable norm prefixes admitting an affordable physical parity."""
    m = len(h8)
    n = 2 * m
    tests, increments = uniformizer_tests(m)
    frontier = [(h8, 0)]
    widths = [1]
    for level in range(n):
        next_layer = []
        pivot = low_pivots.get(level)
        for reading, mask in frontier:
            choices = (reading, times(reading, pivot)) if pivot is not None else (reading,)
            for candidate_mask in (mask, mask ^ increments[level]):
                word = tuple((candidate_mask >> j) & 1 for j in range(n))
                actual = relative_norm(word)
                for r in choices:
                    dot = sum(c * (a - b) for c, a, b in zip(tests[level], actual, r, strict=True))
                    if dot % (1 << (level + 1)):
                        continue
                    if minimum_prefix_weight(candidate_mask, level + 1, n) > bound:
                        continue
                    next_layer.append((r, candidate_mask))
                    if len(next_layer) > live_cap:
                        return None, widths + [len(next_layer)]
        frontier = next_layer
        widths.append(len(frontier))
    return {r for r, _ in frontier}, widths


def orbit_contains(anchor, target, pivots):
    """Match a specified reading by cancelling successive unequal local digits."""
    m = len(anchor)
    r = tuple(x % 8 for x in anchor)
    v = valuation(r)
    by_depth = dict(pivots)
    while True:
        depth = valuation(tuple(a - b for a, b in zip(r, target)))
        if depth == 3 * m:
            return True
        pivot = by_depth.get(depth - v)
        if pivot is None:
            return False
        r = times(r, pivot)
        assert valuation(tuple(a - b for a, b in zip(r, target))) > depth


def mixed_control():
    """Test source coverage on the independently certified degree-128 shell."""
    n, p, omega = 128, 6394600193, 2277866849
    m = n // 2
    word = tuple(int(i in (0, 1, 10, 14, 106)) for i in range(n))
    assert energy(word) == 5 and evaluate(word, omega, p) == 0
    target = relative_norm(word)
    # Its odd energy gives valuation zero. Positive dyadic shifts cannot match.
    assert valuation(target) == 0
    chain = group_filtration(circular_units(m), m)
    rows = reduce_rows(native_basis(m, p, pow(omega, 2, p)), .99)
    units = [row for row in rows if valuation(row) == 0]
    matches = [r for r in units if orbit_contains(r, target, chain)]
    assert not matches
    return {"n": n, "p": p, "omega": omega, "supplied_shell_energy": energy(word),
            "group_order_log2": len(chain), "low_orbit_log2_for_unit_anchor": sum(j < 2*m for j, _ in chain),
            "lower_basis_rows": len(rows), "lower_dyadic_unit_rows": len(units),
            "matching_lower_basis_rows": len(matches)}


def run(n, p, omega, low_cap):
    if n < 4 or n & (n - 1) or p <= 2 or not fmpz(p).is_prime() or pow(omega, n, p) != p - 1:
        raise ValueError("Need dyadic degree >= 4 and an odd prime with a primitive 2n-th root.")
    m = n // 2
    lower = reduce_rows(native_basis(m, p, pow(omega, 2, p)), .99)
    h = min((x for row in lower for x in signed_rotations(row)), key=lambda x: (energy(x), x))
    assert evaluate(h, pow(omega, 2, p), p) == 0
    rows = reduce_rows(native_basis(n, p, omega), .99)
    incumbent = min(map(energy, rows))
    h8 = tuple(x % 8 for x in h)
    v = valuation(h8)
    report = {"n": n, "p": p, "omega": omega, "lower_anchor": h,
              "lower_anchor_energy": energy(h), "native_incumbent": incumbent, "anchor_valuation": v}
    if v >= m:
        return {**report, "status": "orbit cannot contain the norm of a native minimum"}
    units = circular_units(m)
    chain = group_filtration(units, m)
    low = [u for j, u in chain if j < 2 * m - v]
    high = [u for j, u in chain if 2 * m - v <= j < 3 * m - v]
    report.update({"unit_generators": len(units), "group_order": 2 ** len(chain),
                   "low_keys": 2 ** len(low), "readings_per_key": 2 ** len(high),
                   "total_distinct_readings": 2 ** (len(low) + len(high))})
    pivots_by_level = {j + v: u for j, u in chain if j < 2 * m - v}
    reps, widths = affordable_low_keys(h8, pivots_by_level, incumbent - 1, low_cap)
    report["live_prefix_widths"] = widths
    if reps is None:
        return {**report, "status": "affordable prefix count exceeds the configured cap"}
    report["affordable_low_keys"] = len(reps)
    written = set(reps)
    for r in reps:
        written.update(times(r, u) for u in high)
    words, costs = decode(written, p, omega, incumbent - 1)
    report.update({"explicit_readings": len(written), "verified_improvements": len(words), **costs})
    if not words:
        return {**report, "status": "complete orbit produced no strict improvement"}
    winner = min(words, key=lambda x: (energy(x), x))
    assert evaluate(winner, omega, p) == 0
    report.update({"status": "verified improvement", "winner": winner, "winning_energy": energy(winner)})
    # Independent exhaustive verification on the published fixture only.
    if (n, p, omega) == (16, 99713, 43978):
        shorter, nodes, stopped = sphere(rows, energy(winner) - 1, None)
        assert shorter is None and not stopped
        report["native_minimum_certified"] = energy(winner)
        report["independent_lower_sphere_nodes"] = nodes
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=16)
    parser.add_argument("--p", type=int, default=99713)
    parser.add_argument("--omega", type=int, default=43978)
    parser.add_argument("--low-cap", type=int, default=4096)
    parser.add_argument("--mixed-control", action="store_true",
                        help="test coverage of all lower basis rows on a supplied degree-128 shell")
    args = parser.parse_args()
    report = mixed_control() if args.mixed_control else run(args.n, args.p, args.omega, args.low_cap)
    print(json.dumps(report, indent=2))
