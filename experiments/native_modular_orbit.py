"""Replay the native modular orbit and the short-dual cutoff.

Run with python3 experiments/native_modular_orbit.py. Standard library only.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, isqrt


def phase_rank(rows, prime):
    """Row rank over a prime field."""
    pivots = {}
    for row in rows:
        row = [entry % prime for entry in row]
        for col in range(len(row)):
            value = row[col]
            if not value:
                continue
            if col not in pivots:
                inv = pow(value, -1, prime)
                pivots[col] = [z * inv % prime for z in row]
                break
            row = [(x - value * y) % prime for x, y in zip(row, pivots[col])]
    return len(pivots)


def small_orbit():
    n, p, omega, field, cap = 4, 17, 2, 103, 2
    weights = [pow(omega, j, p) for j in range(n)]
    square_sum = sum(a * a for a in weights)
    assert square_sum % p == 0 and pow(omega, n, p) == p - 1
    h = square_sum // p
    root = next(z for z in range(2, field) if pow(z, p, field) == 1)
    phase = [pow(root, j, field) for j in range(p)]

    # (u,v) denotes u*k/p + v*e_0. Price the defining Fourier sum at each
    # point independently of the predicted permutation of theta functions.
    pairs = list(product(range(p), repeat=2))
    checks = 0
    for a in range(p):
        for r, s in pairs:
            total = sum(phase[(a * (h * u * u + 2 * u * v)
                               - h * u * r - u * s - v * r) % p] for u, v in pairs)
            if a == 0:
                expected = p if (r, s) == (0, 0) else 0
            else:
                predicted = -pow(4 * a, -1, p)
                expected = phase[predicted * (h * r * r + 2 * r * s) % p]
            assert total * pow(p, -1, field) % field == expected
            checks += 1

    # Keys are p times the squared norm. Check membership in P/bar(P) by
    # multiplying by the basis p, X^j-omega^(-j) of bar(P), then testing P.
    dual, cube, neighbor, native = (Counter() for _ in range(4))
    for t in range(p):
        center = [(t * a + p // 2) % p - p // 2 for a in weights]
        bound = isqrt(cap) + 1
        for offset in product(range(-bound, bound + 1), repeat=n):
            word = [c + p * z for c, z in zip(center, offset)]  # p times the vector
            squared = sum(c * c for c in word)
            if squared > cap * p * p:
                continue
            assert squared % p == 0
            index = squared // p
            dual[index] += 1
            if t == 0:
                cube[index] += 1
                if sum(a * z for a, z in zip(weights, offset)) % p == 0:
                    native[index] += 1
            if sum(a * z for a, z in zip(weights, word)) % p:
                continue
            for j in range(1, n):
                shift = [-c for c in word[-j:]] + word[:-j]
                inverse_power = pow(omega, -j, p)
                multiplied = [u - inverse_power * v for u, v in zip(shift, word)]
                if any(c % p for c in multiplied):
                    break
                if sum(a * (c // p) for a, c in zip(weights, multiplied)) % p:
                    break
            else:
                neighbor[index] += 1

    for index in range(p * cap + 1):
        integral_part = dual[index] if index % p == 0 else 0
        assert integral_part == cube[index] + neighbor[index] - native[index]
    rows = [[dual[j] * phase[a * j % p] for j in range(p * cap + 1)]
            for a in range(p)]
    rows.append([p * native[j] for j in range(p * cap + 1)])
    rank = phase_rank(rows, field)
    channels = len({j % p for j in dual})
    assert rank == p + 1 and channels == p and native[p] == 0 and dual[p] == 16
    inversion = [p] + [-pow(4 * a, -1, p) % p for a in range(1, p)] + [0]
    translation = [(a + 1) % p for a in range(p)] + [p]
    for a, row in enumerate(rows):
        assert all((z * phase[j % p] - rows[translation[a]][j]) % field == 0
                   for j, z in enumerate(row))
    reached, pending = {(p, 0)}, [(p, 0)]
    while pending:
        first, second = pending.pop()
        for permutation in (inversion, translation):
            pair = (permutation[first], permutation[second])
            if pair not in reached:
                reached.add(pair)
                pending.append(pair)
    assert len(reached) == p * (p + 1)
    print(f"n={n}, p={p}, omega={omega}: {checks} exact S-transform entries in F_{field}")
    print(f"Through squared norm {cap}: {channels} channels, orbit rank {rank}, "
          f"native norm-one count {native[p]}, integral dual norm-one count {dual[p]}")
    print(f"Even translation agrees on all {len(rows)} rows; "
          f"the generators reach all {len(reached)} distinct ordered pairs.")
    print(f"Two-neighbor identity holds at every exponent through squared norm {cap}.")


def large_cutoff():
    n, p, omega = 128, 4_294_968_833, 3_579_871_529
    assert all(p % d for d in range(2, isqrt(p) + 1))
    assert pow(omega, n, p) == p - 1
    weights = [pow(omega, j, p) for j in range(n)]
    signs = (-1, 1)
    residues = {0} | {s * a % p for a in weights for s in signs}
    residues.update((s * a + t * b) % p for a, b in combinations(weights, 2)
                    for s, t in product(signs, repeat=2))
    # Every word through squared norm 4 is the difference of two words through
    # squared norm 2: split its signed sites, or write 2e=e-(-e).
    assert len(residues) == 1 + 2 * n + 4 * comb(n, 2)

    for t in range(1, p):
        center = [(t * a + p // 2) % p - p // 2 for a in weights]
        base = sum(a * a for a in center)
        if 12 * base <= n * p * (p + 1):
            break
    assert base % p == 0
    channels, largest = set(), 0
    for sites in combinations(range(n), n // 64):
        signed_reading = sum(weights[j] * (1 if center[j] > 0 else -1) for j in sites)
        squared = base + sum(p * p - 2 * p * abs(center[j]) for j in sites)
        index, remainder = divmod(squared, p)
        assert remainder == 0 and index % p == (base // p - 2 * t * signed_reading) % p
        channels.add(index % p)
        largest = max(largest, squared)
    assert len(channels) == comb(n, n // 64) and 10 * largest < n * p * p
    print(f"n={n}, p={p}, omega={omega}: {len(residues)} distinct short readings "
          f"certify primal squared minimum > {n // 32}.")
    print(f"t={t}: {len(channels)} distinct channels, largest witnessed squared norm "
          f"{Fraction(largest, p * p)} < {Fraction(n, 10)}.")


if __name__ == "__main__":
    small_orbit()
    large_cutoff()
