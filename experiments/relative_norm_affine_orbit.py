"""Search a lower-prime circular-unit orbit through its exact physical parity spaces."""
import argparse
import json

from folded_anchor_windows import energy, native_basis, reduce_rows
from relative_norm_digits import bits, decode, independent, parities, reduce_bits, relative_norm
from relative_norm_unit_orbit import (
    circular_units, group_filtration, signed_rotations, times, valuation,
)


def parity_charts(anchor):
    """The complete low orbit up to signed root rotations."""
    n = 2 * len(anchor)
    mask = (1 << n) - 1
    for row in parities(anchor)[:1]:
        base = bits(row)
        power = base
        columns = []
        for _ in range(1, n // 2):
            left = ((power << 1) & mask) | (power >> (n - 1))
            right = (power >> 1) | ((power & 1) << (n - 1))
            power = left ^ right  # multiplication by X + X^{-1} in R/2
            columns.append(power)
        yield base, independent(columns)[0]


def affordable_parities(base, direction, n, bound, state_cap):
    """Compute exact suffix costs, then emit just the affordable complete parities."""
    columns = [reduce_bits(1 << i, direction) for i in range(n)]
    target = reduce_bits(base, direction)
    prefix = [{}]
    for column in columns:
        new = prefix[-1].copy()
        residual = reduce_bits(column, new)
        if residual:
            new[residual.bit_length() - 1] = residual
        prefix.append(new)

    costs = [{} for _ in range(n + 1)]
    costs[n][target] = 0
    for i in reversed(range(n)):
        table = costs[i]
        for after, suffix_cost in costs[i + 1].items():
            for bit in (0, 1):
                cost = suffix_cost + bit
                if cost > bound:
                    continue
                before = after ^ columns[i] if bit else after
                if reduce_bits(before, prefix[i]):
                    continue
                if before not in table or cost < table[before]:
                    table[before] = cost
                    if len(table) > state_cap:
                        return None, max(len(t) for t in costs)
    width = max(len(t) for t in costs)
    if 0 not in costs[0]:
        return [], width
    words = []
    stack = [(0, 0, 0, 0)]
    while stack:
        i, state, weight, word = stack.pop()
        if i == n:
            words.append(word)
            continue
        for bit in (0, 1):
            after = state ^ columns[i] if bit else state
            if weight + bit + costs[i + 1].get(after, bound + 1) <= bound:
                stack.append((i + 1, after, weight + bit, word | (bit << i)))
    return words, width


def low_representative(anchor, target, v, pivots):
    """Recover a representative with the requested norm modulo four."""
    m = len(anchor)
    r = tuple(x % 8 for x in anchor)
    while True:
        depth = valuation(tuple(x-y for x, y in zip(r, target, strict=True)))
        if depth >= 2 * m:
            return r
        r = times(r, pivots[depth - v])


def search(anchor, p, omega, bound, state_cap=100000):
    m = len(anchor)
    n = 2 * m
    v = valuation(anchor)
    if v >= m:
        return {"status": "anchor valuation excludes a native minimum"}
    chain = dict(group_filtration(circular_units(m), m))
    high = [g for j, g in chain.items() if 2 * m - v <= j < 3 * m - v]
    masks = set()
    charts = []
    for base, direction in parity_charts(anchor):
        found, width = affordable_parities(base, direction, n, bound, state_cap)
        chart = {"dimension": len(direction), "maximum_suffix_table_size": width}
        charts.append(chart)
        if found is None:
            return {"status": "suffix table exceeds the configured cap", "charts": charts}
        chart["affordable_parities"] = len(found)
        masks.update(found)
    readings = set()
    for mask in masks:
        parity = [(mask >> i) & 1 for i in range(n)]
        r = low_representative(anchor, relative_norm(parity), v, chain)
        readings.add(r)
        readings.update(times(r, g) for g in high)
    hits, stats = decode(readings, p, omega, bound)
    shell = {rotated for hit in hits for rotated in signed_rotations(hit)}
    return {"status": "complete on the orbit", "charts": charts, "written_readings": len(readings),
            **stats, "native_words_after_rotations": len(shell),
            "least_returned_energy": min(map(energy, shell), default=None)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--state-cap", type=int, default=100000)
    args = parser.parse_args()
    n, p, omega = 16, 99713, 43978
    lower = reduce_rows(native_basis(n // 2, p, pow(omega, 2, p)), .99)
    anchor = min((x for row in lower for x in signed_rotations(row)), key=lambda x: (energy(x), x))
    rows = reduce_rows(native_basis(n, p, omega), .99)
    bound = min(map(energy, rows)) - 1
    print(json.dumps(search(anchor, p, omega, bound, args.state_cap), indent=2))
