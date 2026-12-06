"""Audit the permutation obstruction inside one occupied rounding bucket."""

from itertools import combinations

from congruence_dither_anchors import SplitBall, dot, energy, native_rows, subtract
from flint import arb, ctx
from midpoint_rounding_concentration import signed_rotations
from native_rounding_bucket_readout import bucket_counts


def entropy_audit():
    ctx.prec = 160
    beta = arb(67310) / 1_000_000
    half = beta / 2
    delta = arb(1) / 8192
    z = arb(999) / 1000
    log2 = arb(2).log()

    def bits(x):
        return x.log() / log2

    def entropy(x):
        return -x * bits(x) - (1 - x) * bits(1 - x)

    def support_cost(s):
        return entropy(s) + s + (s + beta) * entropy(s / (s + beta))

    q = arb(57)
    units = half * bits(q) + (beta - half) * bits(1 / z)
    units += bits(1 + 2 / q + 2 / (q**4 * (1 - z**5)))
    unit_total = units + support_cost(delta)
    sparse_total = support_cost(half / 2) + support_cost(delta)
    assert unit_total < arb(2494) / 10000
    assert sparse_total < arb(205) / 1000
    assert half / 4 + delta < arb(1) / 60
    print(f"certified entropy rates: units {unit_total}, sparse {sparse_total}")


def priced_anchor(p, powers):
    rows = native_rows(p, powers)
    upper = min(map(energy, rows))
    grade, cap = upper - 1, upper // 2
    guides = sorted({min(signed_rotations(g)) for g in rows if energy(g) <= upper + 1})
    for i, guide in enumerate(guides, 1):
        count, readings, left, right = bucket_counts(guide, powers, p, cap, grade)
        print(f"guide {i}: {left} and {right} states, {count} exact pairs")
        if count != 1 or any(abs(mark) != count for mark in readings.values()):
            continue
        anchor = tuple(x // 2 + (readings.get(j, 0) < 0) for j, x in enumerate(guide))
        valid = [
            y
            for y in SplitBall(p, powers, cap).fiber(dot(powers, anchor) % p, cap)
            if energy(subtract(anchor, y)) == grade
        ]
        assert len(valid) == 1
        return anchor, valid[0], cap, grade
    raise AssertionError("No uniquely priced anchor")


def sign_assignments(sites):
    for plus in combinations(sites, 2):
        for minus in combinations([i for i in sites if i not in plus], 2):
            yield plus, minus


def native_audit():
    n, p, omega = 16, 4166689, 3129791
    powers = tuple(pow(omega, i, p) for i in range(n))
    u, y, cap, b = priced_anchor(p, powers)
    assert cap == 7 and b == 14
    original = set(SplitBall(p, powers, b).fiber(0, b)) - {(0,) * n}
    assert len(original) == 32 and {energy(f) for f in original} == {b}
    zero = [i for i, a in enumerate(u) if a == 0]
    assert len(zero) == 11
    zero_values = sorted(y[i] for i in zero)
    assert zero_values == [-1] * 2 + [0] * 7 + [1] * 2

    physical = 0
    hits = []
    for plus, minus in sign_assignments(zero):
        candidate = list(y)
        for i in zero:
            candidate[i] = int(i in plus) - int(i in minus)
        f = subtract(u, candidate)
        assert energy(candidate) == energy(y) <= cap
        assert energy(u) <= cap and energy(f) == b
        physical += 1
        if dot(f, powers) % p == 0:
            hits.append(tuple(candidate))
    assert physical == 1980 and hits == [y]

    distinct = []
    splits_checked = 0
    for size in range(6, 9):
        for large_side_zero in combinations(zero, size):
            keys = {
                (sum(powers[i] for i in plus) - sum(powers[i] for i in minus)) % p
                for plus, minus in sign_assignments(large_side_zero)
            }
            distinct.append(len(keys))
            splits_checked += 1
    assert min(distinct) >= 90
    print(
        f"fixed anchor: {physical} physically compatible companions and {len(hits)} native match"
    )
    print(
        f"{splits_checked} possible zero-site subsets of a larger half, least distinct keys {min(distinct)}"
    )


if __name__ == "__main__":
    entropy_audit()
    native_audit()
