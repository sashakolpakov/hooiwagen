"""Recover a native first shell via a rank-one recurrence at an unknown split prime.

Uses python-flint. The independent lower-shell check costs O(n^3) signed-site
probes through the fixed bound six. The prefix catalogue and auxiliary-prime
ordering are chosen for the fixture. See RELATIVE_PRONY_PRIME_DISCOVERY.md.
"""

import argparse
from collections import defaultdict
from itertools import combinations, product

from flint import fmpz, fmpz_mod_poly_ctx, fmpz_poly


def signed_words(sites, weight):
    for choice in combinations(sites, weight):
        for signs in product((-1, 1), repeat=weight):
            yield tuple(sign * (j + 1) for j, sign in zip(choice, signs))


def value(code, powers, modulus):
    return sum(powers[x - 1] if x > 0 else -powers[-x - 1] for x in code) % modulus


def coefficients(code, m):
    result = [0] * m
    for entry in code:
        result[abs(entry) - 1] = 1 if entry > 0 else -1
    return result


def empty_below_seven(n, p, omega):
    # If every digit has magnitude <=1, rotate and sign a nonzero site to +1.
    # If there is a double, there are at most two other units; pin the double.
    powers = [pow(omega, j, p) for j in range(n)]
    tables = [{0: [0]}]
    for k in (1, 2):
        by_residue = defaultdict(list)
        for code in signed_words(range(1, n), k):
            mask = sum(1 << (abs(x) - 1) for x in code)
            by_residue[value(code, powers, p)].append(mask)
        tables.append(by_residue)
    for t in tables:
        if -2 % p in t:
            return False
    for e in range(1, 7):
        left = (e - 1) // 2
        right = e - 1 - left
        for code in signed_words(range(1, n), right):
            key = (-1 - value(code, powers, p)) % p
            masks = tables[left].get(key, ())
            if masks:
                mask = sum(1 << (abs(x) - 1) for x in code)
                if any(not (u & mask) for u in masks):
                    return False
    return True


def acquire_prefixes(m, b):
    y = fmpz_poly([0, 1])
    phi = y**m + 1
    records = []
    factors = {}
    for prefix in signed_words(range(m), 2):
        g = fmpz_poly(coefficients(prefix, m))
        residual = (y * g**b - 1) % phi
        norm = abs(phi.resultant(residual))
        assert norm  # No b-th root of y^-1 lies in the smaller field.
        if norm not in factors:
            factors[norm] = tuple(int(ell) for ell, _ in norm.factor())
        records.append((prefix, g, residual, norm))
    # This replay takes the cheapest rational split supply first. The theorem
    # allows all odd lower primes, including nondyadic residue extensions.
    eligible = sorted(
        {ell for f in factors.values() for ell in f if ell % (2 * m * b) == 1}
    )
    if not eligible:
        return 0, {}
    ell = eligible[0]
    ring = fmpz_mod_poly_ctx(ell)
    signatures = defaultdict(list)
    for prefix, g, residual, norm in records:
        if ell not in factors[norm]:
            continue
        root_factor = ring([int(x) for x in residual]).gcd(ring.gen() ** m + 1)
        for root, _ in root_factor.roots():
            theta = int(root)
            ratio = int(g(theta)) % ell
            assert (pow(ratio, b, ell) * theta) % ell == 1
            signatures[theta].append((prefix, ratio))
    print(
        f"{len(records)} signed prefixes, {len(factors)} distinct resultant norms "
        f"through {max(x.bit_length() for x in factors)} bits, "
        f"{len(eligible)} eligible split rational primes."
    )
    print(
        f"First prime {ell} has {len(signatures)} lower sites and "
        f"{sum(map(len, signatures.values()))} compatible site-prefix pairs."
    )
    return ell, signatures


def recover(n, p, omega):
    b = 4
    m = n // b
    assert fmpz(p).is_prime() and pow(omega, n, p) == p - 1
    ell, signatures = acquire_prefixes(m, b)
    native_powers = [pow(omega, b * j, p) for j in range(m)]
    last_inverter = pow(omega, -3, p)
    candidates = [
        (code, value(code, native_powers, p))
        for k in (1, 2, 3)
        for code in signed_words(range(m), k)
    ]
    next_records = queries = 0
    hits = set()
    for theta, boxes in sorted(signatures.items()):
        aux_powers = [pow(theta, j, ell) for j in range(m)]
        keys = defaultdict(list)
        joined = defaultdict(list)
        for code, residue in candidates:
            key = value(code, aux_powers, ell)
            keys[key].append((code, residue))
            joined[key, len(code), residue].append(code)
        for prefix, ratio in boxes:
            right0 = 1 + omega * value(prefix, native_powers, p)
            for middle, residue in keys[pow(ratio, 2, ell)]:
                next_records += 1
                right = (-(right0 + omega**2 * residue) * last_inverter) % p
                for cost in range(1, 5 - len(middle)):
                    queries += 1
                    for last in joined.get((pow(ratio, 3, ell), cost, right), ()):
                        word = [0] * n
                        for lane, code in enumerate(((1,), prefix, middle, last)):
                            word[lane::b] = coefficients(code, m)
                        assert (
                            sum(x * pow(omega, i, p) for i, x in enumerate(word)) % p
                            == 0
                        )
                        assert sum(x * x for x in word) <= 7
                        rr = fmpz_mod_poly_ctx(ell)
                        roots = (rr.gen() ** b - theta).roots()
                        live = [int(x) for x, _ in roots if rr(word)(x)]
                        assert len(roots) == b and live == [pow(ratio, -1, ell)]
                        hits.add(tuple(word))
    print(
        f"{len(candidates)} nonzero short lane words per site; "
        f"{next_records} compatible next-lane records, {queries} terminal lookups, "
        f"{len(hits)} distinct native words."
    )
    return hits


def main():
    n, p, omega = 128, 8276016641, 4977717222
    assert 2 ** (n // 4) <= p < 2 ** (1 + n // 4)
    hits = recover(n, p, omega)
    assert hits and empty_below_seven(n, p, omega)
    chosen = min(hits)
    assert sum(x * x for x in chosen) == 7
    print(
        f"Certified squared minimum 7; word {[(j, c) for j, c in enumerate(chosen) if c]}."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--controls", action="store_true")
    args = parser.parse_args()
    main()
    if args.controls:
        for p, omega in ((5233184513, 3567123032), (6394600193, 2277866849)):
            hits = recover(128, p, omega)
            assert not hits
            print(f"Independent input p={p}: fixed prefix and first prime give no hit through seven.")
