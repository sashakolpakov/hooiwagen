"""Exact theta coefficients of P/bar(P), without a vector/profile inventory.

The nonzero residue cosets use one nonnegative integer cost. The integral
coset uses the ordinary energy/syndrome transfer for P. Standard library.
"""

import json
from math import isqrt
from pathlib import Path
from time import perf_counter


def centered(x, p):
    x %= p
    return x if x <= p // 2 else x - p


def hensel_root(n, p, r):
    q = p * p
    f = (pow(r, n, q) + 1) % q
    assert f % p == 0
    correction = -(f // p) * pow(n * pow(r, n - 1, p), -1, p) % p
    rho = r + p * correction
    assert pow(rho, n, q) == q - 1
    return rho


def orbit_representatives(n, p, r):
    unseen = set(range(1, p))
    representatives = []
    while unseen:
        t = min(unseen)
        orbit = {t * pow(r, j, p) % p for j in range(2 * n)}
        assert len(orbit) == 2 * n
        assert orbit <= unseen
        unseen.difference_update(orbit)
        representatives.append(t)
    return representatives


def cost_options(a, p, limit):
    # p*u²+2*a*u >= p*|u|*(|u|-1)+|u|.
    radius = isqrt(limit // p) + 2
    return [(u, p * u * u + 2 * a * u)
            for u in range(-radius, radius + 1)
            if 0 <= p * u * u + 2 * a * u <= limit]


def coset_counts(a, p, cap, trace_target=None):
    norm_numerator = sum(x * x for x in a)
    assert norm_numerator % p == 0
    baseline = norm_numerator // p  # p times centered energy
    limit = p * cap - baseline
    if limit < 0:
        return [0] * (cap + 1), None, baseline, 0
    options = [cost_options(x, p, limit) for x in a]
    dp = [0] * (limit + 1)
    dp[0] = 1
    history = [dp] if trace_target is not None else None
    transitions = 0
    for choices in options:
        out = [0] * (limit + 1)
        for u, cost in choices:
            for old in range(limit - cost + 1):
                count = dp[old]
                if count:
                    out[old + cost] += count
                    transitions += 1
        dp = out
        if history is not None:
            history.append(dp)
    coefficients = [dp[p * energy - baseline]
                    if 0 <= p * energy - baseline <= limit else 0
                    for energy in range(cap + 1)]
    witness = None
    if trace_target is not None:
        target = p * trace_target - baseline
        assert 0 <= target <= limit and dp[target]
        word = []
        for i in range(len(a) - 1, -1, -1):
            for u, cost in options[i]:
                if target >= cost and history[i][target - cost]:
                    word.append(a[i] + p * u)
                    target -= cost
                    break
            else:
                raise AssertionError("missing cost predecessor")
        assert target == 0
        witness = list(reversed(word))
    return coefficients, witness, baseline, transitions


def native_counts(n, p, r, cap, trace_target=None):
    width = (cap + 1) * p
    dp = [0] * width
    dp[0] = 1
    history = [dp] if trace_target is not None else None
    radius = isqrt(cap)
    transitions = 0
    for j in range(n):
        weight = pow(r, j, p)
        out = [0] * width
        for u in range(-radius, radius + 1):
            cost = u * u
            shift = u * weight % p
            for energy in range(cap - cost + 1):
                start, dest = energy * p, (energy + cost) * p
                for residue in range(p):
                    count = dp[start + residue]
                    if count:
                        out[dest + (residue + shift) % p] += count
                        transitions += 1
        dp = out
        if history is not None:
            history.append(dp)
    coefficients = [dp[energy * p] for energy in range(cap + 1)]
    witness = None
    if trace_target is not None:
        energy, residue = trace_target, 0
        assert dp[energy * p]
        word = []
        for j in range(n - 1, -1, -1):
            weight = pow(r, j, p)
            for u in range(-radius, radius + 1):
                old = (residue - u * weight) % p
                if energy >= u * u and history[j][(energy - u * u) * p + old]:
                    word.append(p * u)
                    energy -= u * u
                    residue = old
                    break
            else:
                raise AssertionError("missing native predecessor")
        assert energy == residue == 0
        witness = list(reversed(word))
    return coefficients, witness, transitions


def multiply(a, b, cap):
    out = [0] * (cap + 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b[:cap + 1 - i]):
            out[i + j] += x * y
    return out


def power(a, e, cap):
    out = [1] + [0] * cap
    while e:
        if e & 1:
            out = multiply(out, a, cap)
        a = multiply(a, a, cap)
        e //= 2
    return out


def modular_check(coefficients, n, cap):
    theta = [0] * (cap + 1)
    theta[0] = 1
    for j in range(1, isqrt(cap) + 1):
        theta[j * j] = 2
    delta = [0, 1] + [0] * (cap - 1)
    for exponent in range(1, cap + 1):
        if exponent % 2 == 1 or exponent % 4 == 0:
            factor = [1] + [0] * cap
            factor[exponent] = -1
            delta = multiply(delta, power(factor, 8, cap), cap)
    basis = [multiply(power(theta, n - 8 * j, cap), power(delta, j, cap), cap)
             for j in range(n // 8 + 1)]
    coordinates = []
    reconstructed = [0] * (cap + 1)
    for j, row in enumerate(basis):
        assert row[j] == 1 and all(x == 0 for x in row[:j])
        a = coefficients[j] - reconstructed[j]
        coordinates.append(a)
        reconstructed = [x + a * y for x, y in zip(reconstructed, row)]
    assert reconstructed == coefficients
    return coordinates


def main():
    n, p, r, cap = 32, 193, 94, 32
    started = perf_counter()
    assert pow(r, n, p) == p - 1 and pow(r, 2 * n, p) == 1
    inverse_n = pow(n, -1, p)
    v = [inverse_n * pow(r, j, p) % p for j in range(n)]
    rho = hensel_root(n, p, r)
    value = sum(x * pow(rho, j, p * p) for j, x in enumerate(v)) % (p * p)
    assert value % p == 0
    c = value // p
    assert sum(x * x for x in v) % p == 0
    assert sum(x * x for x in v) // p % p == 2 * c * inverse_n % p
    reps = orbit_representatives(n, p, r)
    assert len(reps) == (p - 1) // (2 * n)
    total, _, native_transitions = native_counts(n, p, r, cap)
    native = total[:]
    cosets = []
    for t in reps:
        a = [centered(t * x, p) for x in v]
        coefficients, _, baseline, transitions = coset_counts(a, p, cap)
        total = [x + 2 * n * y for x, y in zip(total, coefficients)]
        first = next((k for k in range(1, cap + 1) if coefficients[k]), None)
        coset_witness = None
        if first is not None:
            _, coset_witness, _, _ = coset_counts(a, p, first, first)
            assert sum(x * x for x in coset_witness) == first * p * p
            assert sum(x * pow(rho, j, p * p) for j, x in enumerate(coset_witness)) % (p * p) == 0
            assert all((x - y) % p == 0 for x, y in zip(coset_witness, a))
        limit = p * cap - baseline
        scans = sum(limit - cost + 1 for x in a for _, cost in cost_options(x, p, limit)) if limit >= 0 else 0
        cosets.append(dict(t=t, baseline_scaled=baseline,
                           coefficients=coefficients, positive_transitions=transitions,
                           scanned_transitions=scans, first_energy=first,
                           first_witness_numerator=coset_witness))
    minimum = next(j for j in range(1, cap + 1) if total[j])
    if native[minimum]:
        _, witness, _ = native_counts(n, p, r, minimum, minimum)
        source = 'integral_coset'
    else:
        record = next(row for row in cosets if row['coefficients'][minimum])
        a = [centered(record['t'] * x, p) for x in v]
        _, witness, _, _ = coset_counts(a, p, minimum, minimum)
        source = record['t']
    assert sum(x * x for x in witness) == minimum * p * p
    assert sum(x * pow(rho, j, p * p) for j, x in enumerate(witness)) % (p * p) == 0
    for exponent in range(1, 2 * n, 2):
        root = pow(r, exponent, p)
        if root != pow(r, -1, p):
            assert sum(x * pow(root, j, p) for j, x in enumerate(witness)) % p == 0
    assert minimum == 3 and total[minimum] == 1024
    coordinates = modular_check(total, n, cap)
    result = dict(n=n, p=p, r=r, cap=cap, rho=rho, c=c,
                  residue_orbit_representatives=reps, native_coefficients=native,
                  nonzero_cosets=cosets, theta_coefficients=total,
                  modular_coordinates=coordinates, minimum=minimum,
                  signed_minimizers=total[minimum], witness_numerator=witness,
                  witness_denominator=p, witness_source=source,
                  native_positive_transitions=native_transitions,
                  native_scanned_transitions=n * p * sum(cap - u * u + 1
                      for u in range(-isqrt(cap), isqrt(cap) + 1)),
                  elapsed_seconds=round(perf_counter() - started, 6))
    path = Path(__file__).with_name('results.json')
    path.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: result[key] for key in
                      ('residue_orbit_representatives', 'modular_coordinates',
                       'minimum', 'signed_minimizers', 'witness_source', 'elapsed_seconds')}, indent=2))


if __name__ == '__main__':
    main()
