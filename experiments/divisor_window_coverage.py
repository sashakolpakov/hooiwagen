"""Check the degree-128 row catalogue, then audit its divisor support.

Run with Python and python-flint. The retrospective primes are first used
after all LLL bases have been fixed. No polynomial is read from a saved pool.
"""

from itertools import combinations

from flint import fmpz, fmpz_mod_poly_ctx
from flint import fmpz_poly

from folded_anchor_windows import energy, native_basis, reduce_rows


def acquire_rows(n, prime, root):
    auxiliary = 2 * n
    while not fmpz(auxiliary).is_prime():
        auxiliary += 1
    roots = [r for r in range(auxiliary) if pow(r, n, auxiliary) == auxiliary - 1]
    rows = reduce_rows(native_basis(n, prime, root), 0.99)
    inverse = pow(prime, -1, auxiliary)
    for other in roots:
        crt = root + prime * ((other - root) * inverse % auxiliary)
        assert crt % prime == root and crt % auxiliary == other
        rows.extend(reduce_rows(native_basis(n, prime * auxiliary, crt), 0.99))
    return rows, len(roots) + 1


def audit_prime(rows, n, prime):
    ring = fmpz_mod_poly_ctx(prime)
    modulus = ring.gen() ** n + 1
    assert len(modulus.roots()) == n
    hit_count = 0
    seen = set()
    for word in rows:
        common = modulus.gcd(ring(word))
        if common.degree() > 0:
            hit_count += 1
            seen.update(int(r) for r, _ in common.roots())
    return hit_count, len(seen)


def balanced_product(values):
    values = list(values)
    while len(values) > 1:
        paired = [values[i] * values[i + 1] for i in range(0, len(values) - 1, 2)]
        if len(values) % 2:
            paired.append(values[-1])
        values = paired
    return values[0] if values else fmpz(1)


def pair_prime_list(rows, n, prime, prime_cap):
    selected = []
    for i in range(0, len(rows), n):
        # Stable sorting breaks energy ties in the original basis order.
        selected.extend(sorted(rows[i:i + n], key=energy)[:4])
    modulus = fmpz_poly([0, 1]) ** n + 1
    cofactors = []
    best = None
    for left, right in combinations(selected, 2):
        for sign in (1, -1):
            word = [a + sign * b for a, b in zip(left, right)]
            cost = energy(word)
            if cost == 0:
                continue
            norm = abs(modulus.resultant(fmpz_poly(word)))
            assert norm % prime == 0
            cofactors.append(norm // prime)
            best = cost if best is None else min(best, cost)

    split = [fmpz(q) for q in range(2 * n + 1, prime_cap + 1, 2 * n) if fmpz(q).is_prime()]
    common = balanced_product(cofactors).gcd(balanced_product(split))
    # At this reference cap simple division is sufficient to read out the set.
    found = {int(q) for q in split if common % q == 0}
    print(f"{len(cofactors)} nonzero signed pairs, least energy {best}", flush=True)
    print(f"{len(found)} of {len(split)} split primes divide pair norms", flush=True)
    return found


def main():
    n, prime = 128, 6394600193
    root = pow(2277866849, 3, prime)
    rows, calls = acquire_rows(n, prime, root)
    best = min(map(energy, rows))
    print(f"{calls} bases, {len(rows)} rows, least energy {best}", flush=True)
    assert (calls, len(rows), best) == (129, 16512, 8)

    found = pair_prime_list(rows, n, prime, 2**25)
    assert len(found) == 13873
    # These primes come from the independently certified minimum orbit.
    expected = {257: (16432, 128), 40193: (52, 42), 5726209: (0, 0)}
    for ell, counts in expected.items():
        assert ell in found
        measured = audit_prime(rows, n, ell)
        assert measured == counts
        print(f"{ell}: {measured[0]} rows, {measured[1]} distinct places", flush=True)


if __name__ == "__main__":
    main()
