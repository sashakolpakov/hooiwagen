"""Acquire a foreign split prime from a Galois minor on the degree-64 fixture.

Run with python-flint: python experiments/orbit_minor_panel.py
The next LLL energy level and its two smallest coprime cofactor norms select
the anchors. The minor is factored before the orientation search or shell audit.
"""
from itertools import combinations, product
from math import gcd
import json

from flint import fmpz, fmpz_mod_poly_ctx, fmpz_poly

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows


def substitute_power(word, exponent):
    n = len(word)
    out = [0] * n
    for i, v in enumerate(word):
        wraps, j = divmod(exponent * i, n)
        out[j] += -v if wraps % 2 else v
    return out


def choose_anchors(rows, modulus, prime):
    costs = sorted(set(map(energy, rows)))
    band = [(abs(int(modulus.resultant(fmpz_poly(row)))), index)
            for index, row in enumerate(rows) if energy(row) == costs[1]]
    by_index = [(i, j) for (a, i), (b, j) in combinations(band, 2) if gcd(a, b) == prime]
    for (_, i), (_, j) in combinations(sorted(band), 2):
        pair = tuple(sorted((i, j)))
        if pair in by_index:
            return costs[0], costs[1], pair, by_index.index(pair) + 1
    raise ValueError("no qualifying pair at the next LLL energy level")


def discover(n, prime, root):
    rows = reduce_rows(native_basis(n, prime, root), .99)
    x = fmpz_poly([0, 1])
    modulus = x**n + 1
    incumbent, anchor_cost, pair, index_order = choose_anchors(rows, modulus, prime)
    a, b = (rows[i] for i in pair)
    # Fixed menu with the unshifted ratio and its cubic Galois conjugate.
    minor = (fmpz_poly(a) * fmpz_poly(substitute_power(b, 3))
             - fmpz_poly(b) * fmpz_poly(substitute_power(a, 3))) % modulus
    norm = abs(int(modulus.resultant(minor)))
    if not norm:
        raise ValueError("the cubic minor is identically zero")
    factors = [(int(q), int(v)) for q, v in fmpz(norm).factor()]
    assert all(fmpz(q).is_prime() for q, _ in factors)
    ell = min(q for q, _ in factors if q != prime and q % (2*n) == 1)
    ring = fmpz_mod_poly_ctx(ell)
    roots = sorted(int(u) for u, _ in (ring.gen()**n + 1).roots())
    assert len(roots) == n
    collisions = []
    for u in roots:
        v = pow(u, 3, ell)
        if u != v and evaluate(b, u, ell) and evaluate(b, v, ell):
            ratio = evaluate(a, u, ell) * pow(evaluate(b, u, ell), -1, ell) % ell
            if (evaluate(a, v, ell) - ratio * evaluate(b, v, ell)) % ell == 0:
                collisions.append((u, v, ratio))
    assert collisions
    info = dict(lll_best=incumbent, anchor_cost=anchor_cost, rows=pair,
                coprime_pair_rank_in_row_order=index_order, minor_norm=norm,
                minor_factorization=factors, discovered_prime=ell,
                anchor_norms=[abs(int(modulus.resultant(fmpz_poly(row)))) for row in (a, b)],
                cubic_collisions=collisions, distinct_orientation_pairs=n*(n-1)//2)
    assert all(t % ell != 0 for t in info["anchor_norms"])
    return info, a, b, roots


def price_anchor_differences(a, b, roots, ell, prime, omega, cap):
    n = len(a)
    x = fmpz_poly([0, 1])
    modulus = x**n + 1
    # (1-X)(1+...+X^(n-1))=2 in the negacyclic ring.
    inverse_numerator = fmpz_poly([1] * n)
    candidates = []
    fits = 0
    trials = 0
    for shift in range(n):
        rotated = (x**shift * fmpz_poly(b)) % modulus
        for sign in (-1, 1):
            trials += 1
            difference = fmpz_poly(a) + sign * rotated
            zeros = [u for u in roots if int(difference(u)) % ell == 0]
            if len(zeros) < 2:
                continue
            fits += 1
            twice = (difference * inverse_numerator) % modulus
            if any(c % 2 for c in twice.coeffs()):
                continue
            word = [int(twice[i] // 2) for i in range(n)]
            cost = energy(word)
            if 0 < cost <= cap:
                assert ((1 - x) * fmpz_poly(word)) % modulus == difference
                assert evaluate(word, omega, prime) == 0
                assert all(evaluate(word, u, ell) == 0 for u in zeros)
                candidates.append((cost, shift, sign, zeros, word))
    if not candidates:
        raise ValueError("no word through the cap in the signed difference search")
    return min(candidates), trials, fits


def exclude_smaller(n, prime, omega, winner_cost):
    # In this fixture the lower cap is three. Normalize a unit digit to +1 at
    # site zero by signed rotation; all other coordinates are 0 or +/-1.
    assert 1 <= winner_cost <= 4
    powers = [pow(omega, i, prime) for i in range(n)]
    checked = []
    for cost in range(1, winner_cost):
        count = 0
        for sites in combinations(range(1, n), cost - 1):
            for signs in product((-1, 1), repeat=cost-1):
                assert (1 + sum(s * powers[i] for s, i in zip(signs, sites))) % prime != 0
                count += 1
        checked.append(count)
    return checked


def main():
    n, prime, omega = 64, 78977, 51892
    assert fmpz(prime).is_prime() and pow(omega, n, prime) == prime - 1
    info, a, b, roots = discover(n, prime, omega)
    ell = info["discovered_prime"]
    hit, trials, fits = price_anchor_differences(a, b, roots, ell, prime, omega, info["lll_best"])
    cost, shift, sign, zeros, word = hit
    x = fmpz_poly([0, 1])
    modulus = x**n + 1
    shifted_b = (x**shift * fmpz_poly(b)) % modulus
    shifted_coeffs = [int(shifted_b[i]) for i in range(n)]
    nonreal_test = (fmpz_poly(a) * fmpz_poly(substitute_power(shifted_coeffs, -1))
                    - fmpz_poly(substitute_power(a, -1)) * shifted_b) % modulus
    assert nonreal_test  # The two-plane qualifies for the height-free spectral test.
    longer = fmpz_poly(a) + sign * shifted_b
    norm = abs(int(modulus.resultant(fmpz_poly(word))))
    assert len(zeros) == 2 and norm == 2 * prime * ell**2
    info.update(shift=shift, sign=sign, orientations=zeros, word_norm=norm,
                signed_shift_trials=trials, two_root_fits=fits, minimum=cost,
                longer_anchor_energy=sum(int(v)**2 for v in longer.coeffs()),
                nonreal_winning_pencil=bool(nonreal_test),
                witness=[(i, v) for i, v in enumerate(word) if v],
                lower_shell_pins=exclude_smaller(n, prime, omega, cost))
    print(json.dumps(info, indent=2))


if __name__ == "__main__":
    main()
