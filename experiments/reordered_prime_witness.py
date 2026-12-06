"""Recover a native word by two exact LLL runs and certify the default first shell.

Run with python-flint installed: python experiments/reordered_prime_witness.py
The lower-bound check uses only the native modulus and root.
"""
from itertools import combinations, product
import json

from flint import fmpz, fmpz_mod_poly_ctx, fmpz_poly

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows


def search_rows(n, prime, omega):
    charts = []
    winners = []
    for exponent in (1, 3):
        root = pow(omega, exponent, prime)
        rows = reduce_rows(native_basis(n, prime, root), .99)
        best = None
        for index, row in enumerate(rows):
            # Pull the word from the chart at omega^exponent back to omega.
            word = [0] * n
            for j, digit in enumerate(row):
                wrap, place = divmod(exponent * j, n)
                word[place] = -digit if wrap % 2 else digit
            cost = energy(word)
            assert cost == energy(row) and cost > 0
            assert evaluate(word, omega, prime) == 0
            if best is None or cost < best[0]:
                best = cost, index, word
        cost, index, word = best
        charts.append(dict(exponent=exponent, energy=cost, row_index=index))
        winners.append((cost, exponent, word))
    return charts, min(winners)[2]


def signed_subsets(powers, prime, max_size):
    """Signed sites in increasing physical order, excluding the pinned site zero."""
    for size in range(max_size + 1):
        signs = list(product((-1, 1), repeat=size))
        for sites in combinations(range(1, len(powers)), size):
            for pattern in signs:
                residue = sum(sign * powers[i] for sign, i in zip(pattern, sites)) % prime
                yield residue, tuple(sign * i for sign, i in zip(pattern, sites))


def certify_through_six(n, prime, omega):
    powers = [pow(omega, i, prime) for i in range(n)]
    # Without a unit digit only one nonzero digit, +/-2, fits. All are nonnative.
    assert all(2 * a % prime for a in powers)
    # Signed rotation moves any unit digit to +1 at site zero. With no double
    # digit, split the remaining <=5 signed sites into <=2 then <=3. For a
    # fixed left residue only its earliest ending representative is needed.
    left = {}
    left_count = 0
    for residue, sites in signed_subsets(powers, prime, 2):
        last = abs(sites[-1]) if sites else 0
        if residue not in left or last < left[residue][0]:
            left[residue] = last, sites
        left_count += 1
    right_count = 0
    for residue, sites in signed_subsets(powers, prime, 3):
        first = abs(sites[0]) if sites else n
        prefix = left.get((-1 - residue) % prime)
        if prefix is not None and prefix[0] < first:
            raise ValueError(f"unit-digit witness through six: pin +1, sites {prefix[1] + sites}")
        right_count += 1
    # With a double digit, at most one more unit remains besides the pin.
    # The signed powers away from zero are distinct since omega has order 2n.
    unit = {0: 0}
    for i in range(1, n):
        for sign in (-1, 1):
            unit[sign * powers[i] % prime] = sign * i
    assert len(unit) == 2 * (n - 1) + 1
    for i in range(1, n):
        for sign in (-1, 1):
            other = unit.get((-1 - 2 * sign * powers[i]) % prime)
            if other is not None and abs(other) != i:
                raise ValueError(f"mixed witness through six: pin +1, double {sign*i}, unit {other}")
    return dict(excluded_through=6, left_subsets=left_count, right_subsets=right_count,
                left_residues=len(left), signed_double_tests=2 * (n - 1))


def oriented_factors(word, prime, omega):
    n = len(word)
    polynomial = fmpz_poly(word)
    x = fmpz_poly([0, 1])
    norm = abs(int((x**n + 1).resultant(polynomial)))
    assert norm % prime == 0
    cofactor = norm // prime
    assert cofactor != prime and fmpz(cofactor).is_prime()
    factors = []
    for modulus in (prime, cofactor):
        ring = fmpz_mod_poly_ctx(modulus)
        divisor = (ring.gen()**n + 1).gcd(ring(word))
        assert divisor.degree() == 1 and divisor[1] == 1
        root = -int(divisor[0]) % modulus
        if modulus == prime:
            assert root == omega
        child = pow(root, 4, modulus)
        assert pow(child, n // 4, modulus) == modulus - 1
        factors.append(dict(prime=modulus, upper_root=root, fourth_power=child))
    return norm, factors


def main():
    n, prime, omega = 128, 5233184513, 3567123032
    assert fmpz(prime).is_prime() and pow(omega, n, prime) == prime - 1
    charts, word = search_rows(n, prime, omega)
    norm, factors = oriented_factors(word, prime, omega)
    lower = certify_through_six(n, prime, omega)
    assert energy(word) == lower["excluded_through"] + 1
    print(json.dumps(dict(n=n, prime=prime, root=omega, charts=charts, minimum=energy(word),
                          signed_word=[(i, x) for i, x in enumerate(word) if x],
                          lower_bound=lower, absolute_norm=norm, factors=factors), indent=2))


if __name__ == "__main__":
    main()
