"""Exact input-only binomial divisions of native LLL donors on the degree-32 fixture."""

from collections import Counter
from math import gcd

import numpy as np
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows


def rotate(w, k):
    n = len(w)
    j = k % n
    sign = (-1) ** (k // n)
    return [sign * (w[i - j] if i >= j else -w[i - j]) for i in range(n)]


def canon(w):
    return min(tuple(rotate(w, k)) for k in range(2 * len(w)))


def inverse_twice(w, r):
    n = len(w)
    if r == n:
        return w[:]
    return [sum(col) for col in zip(*(rotate(w, k * r) for k in range(n // gcd(n, r))))]


def x_to_pi_table(n):
    """Images of X^i after X=1+pi, represented by little-endian binary polynomials."""
    values = [1]
    for _ in range(n - 1):
        values.append(values[-1] ^ (values[-1] << 1))
    return values


def parity_in_pi(word, powers):
    result = 0
    for coefficient, value in zip(word, powers):
        if coefficient % 2:
            result ^= value
    return result


def product_pi(a, b, limit):
    result = 0
    while b:
        low = b & -b
        result ^= a << (low.bit_length() - 1)
        b ^= low
    return result & ((1 << limit) - 1)


def inverse_pi(a, limit):
    assert a % 2 == 1
    result = 1
    for i in range(1, limit):
        if (product_pi(a, result, i + 1) >> i) & 1:
            result |= 1 << i
    return result


def failed_prefixes(numerators, norms, wins, grade):
    """Count failed parity classes after all numerator rotations at this trial grade."""
    n = numerators.shape[1]
    powers = x_to_pi_table(n)
    light = np.flatnonzero((norms > 0) & (norms < 2 * grade))
    parities = {int(i): parity_in_pi(numerators[i].tolist(), powers) for i in light}
    by_length = {}
    exclusions = 0
    for r in range(1, n):
        g = gcd(n, r)
        length = n - g
        mask = (1 << length) - 1
        unit = (1 ^ powers[r]) >> g
        inv = inverse_pi(unit, length)
        assert product_pi(unit, inv, length) == 1
        nodes = by_length.setdefault(length, set())
        for i in light:
            if i in wins[r] or i in wins[n - r]:
                continue
            y = parities[int(i)]
            if y & ((1 << g) - 1):
                continue
            exclusions += 1
            root = product_pi(y >> g, inv, length)
            # A native input word and its rotations give equally valid obstructions.
            for _ in range(n):
                nodes.add(root)
                root = (root ^ (root << 1)) & mask

    counted = {}
    for length, nodes in sorted(by_length.items()):
        keep = {
            x
            for x in nodes
            if all(
                (x & ((1 << shorter) - 1)) not in prefix
                for shorter, prefix in counted.items()
            )
        }
        counted[length] = keep
    total = sum(len(S) << (n - l) for l, S in counted.items())
    return {
        "grade": grade,
        "strict_numerators": len(light),
        "nonempty_failed_constraints": exclusions,
        "minimal_prefix_counts": {l: len(S) for l, S in counted.items()},
        "original_parity_patterns_excluded": total,
    }, counted


def run():
    n, p, omega = 32, 79228162514264337593544297601, 10036722331269305444635444603
    rows = reduce_rows(native_basis(n, p, omega), 0.99)
    cap = min(map(energy, rows))
    assert all(evaluate(v, omega, p) == 0 for v in rows)
    assert n * (2 * n * max(abs(x) for row in rows for x in row)) ** 2 < 2**63
    catalog = [(i, -1, 0) for i in range(n)]
    catalog.extend(
        (i, j, h) for i in range(n) for j in range(i, n) for h in range(2 * n)
    )
    i, j, h = np.array(catalog).T
    pair = (j >= 0)[:, None]

    def build(pool):
        # Sentinel singles have zero second contribution, irrespective of j=-1.
        orbit = np.array(
            [[rotate(v, k) for k in range(2 * n)] for v in pool], dtype=np.int64
        )
        return orbit[i, 0] + pair * orbit[j, h]

    numerators = build(rows)
    norms = (numerators * numerators).sum(axis=1)
    direct = {canon(z.tolist()) for z in numerators[(norms > 0) & (norms <= cap)]}
    found = set()
    first = None
    retained = {}
    integral = nonzero = 0
    for r in range(1, n + 1):
        doubled = build([inverse_twice(v, r) for v in rows])
        admits = np.all(doubled % 2 == 0, axis=1)
        integral += int(np.count_nonzero(admits))
        squared = (doubled * doubled).sum(axis=1)
        nonzero += int(np.count_nonzero(admits & (squared > 0)))
        retained[r] = {}
        for k in np.flatnonzero(admits & (squared > 0) & (squared <= 4 * cap)):
            w = (doubled[k] // 2).tolist()
            assert evaluate(w, omega, p) == 0
            assert [a - b for a, b in zip(w, rotate(w, r))] == numerators[k].tolist()
            retained[r][int(k)] = energy(w)
            orbit = canon(w)
            if energy(w) < cap and first is None:
                first = (r, catalog[k], int(norms[k]), w)
            found.add(orbit)
    result = {
        "cap": cap,
        "donor_orbits": len({canon(v) for v in rows}),
        "literal_catalog": len(catalog),
        "direct_orbits": sorted(energy(w) for w in direct),
        "quotient_trials": n * len(catalog),
        "integral_trials": integral,
        "nonzero_integral_trials": nonzero,
        "new_orbits": dict(Counter(energy(w) for w in found - direct)),
        "first": first,
    }
    assert result["direct_orbits"] == [199] and result["new_orbits"] == {190: 1}
    assert first[:3] == (3, (2, 24, 55), 358)
    grade = min(energy(w) for w in found)
    wins = {
        r: {i for i, val in records.items() if val == grade}
        for r, records in retained.items()
    }
    cuts, prefixes = failed_prefixes(numerators, norms, wins, grade)
    for f in found:
        if energy(f) != grade:
            continue
        for h in range(n):
            y = parity_in_pi(rotate(f, h), x_to_pi_table(n))
            assert all((y & ((1 << l) - 1)) not in S for l, S in prefixes.items())
    result["failed_parity_cuts"] = cuts
    print(result)


if __name__ == "__main__":
    run()
