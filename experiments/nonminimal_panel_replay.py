"""Recover a cofactor panel from strictly longer native LLL rows.

Run: python experiments/nonminimal_panel_replay.py
Requires python-flint. The schedule ends at 89, the first successful exponent
in the original fixture audit. No minimum, cofactor or reference norm enters
selection. The independent lower-shell check runs afterwards.
"""
import json

from flint import fmpz, fmpz_mat, fmpz_mod_poly_ctx, fmpz_poly

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from reordered_prime_witness import certify_through_six
from scattered_residue_replay import rotate
from tower_line_heights import tower_certificate


def native_rows(n, prime, root, exponent):
    rows = reduce_rows(native_basis(n, prime, pow(root, exponent, prime)), .99)
    for row in rows:
        word = [0] * n
        for j, digit in enumerate(row):
            wraps, place = divmod(exponent * j, n)
            word[place] = -digit if wraps % 2 else digit
        assert evaluate(word, root, prime) == 0
        yield word


def binomial_cycles(n):
    """Recurrences for (1 + sign*X^shift)u = g modulo X^n+1."""
    for shift in range(1, n, 2):
        for sign in (-1, 1):
            steps = []
            j = 0
            for _ in range(n):
                wraps, j = divmod(j + shift, n)
                steps.append((j, sign if wraps else -sign))
            assert j == 0
            yield shift, sign, steps


def bounded_quotient(word, steps, cap):
    # Starting at u[0] and going around this cycle ends at correction - u[0].
    correction = 0
    for j, factor in steps:
        correction = word[j] + factor * correction
    if correction % 2:
        return None
    current = correction // 2
    cost = 0
    quotient = [0] * len(word)
    for j, factor in steps:
        current = word[j] + factor * current
        cost += current * current
        if cost > cap:
            return None
        quotient[j] = current
    assert 2 * current == correction
    return quotient


def sparse(word):
    return [(i, z) for i, z in enumerate(word) if z]


def oriented_prime_factors(word):
    n = len(word)
    cyclotomic = fmpz_poly([1] + [0] * (n - 1) + [1])
    norm = abs(int(cyclotomic.resultant(fmpz_poly(word))))
    oriented = []
    for prime, power in fmpz(norm).factor():
        prime = int(prime)
        assert power == 1 and fmpz(prime).is_prime()
        ring = fmpz_mod_poly_ctx(prime)
        divisor = (ring.gen()**n + 1).gcd(ring(word))
        assert divisor.degree() == 1 and divisor[1] == 1
        oriented.append((prime, -int(divisor[0]) % prime))
    return norm, oriented


def select(n, prime, root):
    first = list(native_rows(n, prime, root, 1))
    cap = min(map(energy, first)) - 1
    cycles = list(binomial_cycles(n))
    x = fmpz_poly([0, 1])
    cyclotomic = x**n + 1
    counts = dict(charts=0, rows=0, rows_in_energy_band=0, norm_survivors=0, divisions=0)
    for exponent in range(1, 90, 2):
        rows = first if exponent == 1 else list(native_rows(n, prime, root, exponent))
        counts["charts"] += 1
        for index, word in enumerate(rows):
            counts["rows"] += 1
            cost = energy(word)
            if not cap < cost <= 2 * cap:
                continue
            counts["rows_in_energy_band"] += 1
            norm = abs(int(cyclotomic.resultant(fmpz_poly(word))))
            # One dyadic prime, and the dyadically stripped ideal meets c=8/5.
            if norm % 4 != 2 or (5 * cap)**n >= 8**n * (norm // 2)**2:
                continue
            counts["norm_survivors"] += 1
            for shift, sign, steps in cycles:
                counts["divisions"] += 1
                f = bounded_quotient(word, steps, cap)
                if f is None:
                    continue
                divisor = 1 + sign * x**shift
                assert (divisor * fmpz_poly(f)) % cyclotomic == fmpz_poly(word)
                assert abs(int(cyclotomic.resultant(divisor))) == 2
                assert 0 < energy(f) <= cap and evaluate(f, root, prime) == 0
                fnorm, factors = oriented_prime_factors(f)
                assert norm == 2 * fnorm and (prime, root) in factors
                rotations = fmpz_mat([rotate(f, power) for power in range(n)])
                heights = tower_certificate(rotations * rotations.transpose(), energy(f), (43, 28))
                # The ideal (g)/P differs from the true cofactor (f)/P by
                # one prime of norm 2. Its discrepancy multiplier is 2^(2/n).
                assert heights["all_edges_pass"] and 4 * (43 * 5)**n < (28 * 8)**n
                smaller_rows = [i for i, row in enumerate(rows) if energy(row) <= cap]
                return dict(cap=cap, counts=counts, exponent=exponent, row_index=index,
                            anchor_energy=cost, anchor=sparse(word), anchor_norm=norm,
                            shift=shift, sign=sign, witness_energy=energy(f), witness=sparse(f),
                            witness_norm=fnorm, witness_prime_ideals=factors,
                            panel_discrepancy_norm=2, tower_height_certificate=heights,
                            full_panel_net_margin_positive=16*(5*cap)**n < (8**n)*norm**2,
                            same_basis_rows_at_or_below_cap=smaller_rows)
    raise RuntimeError("No qualifying row and quotient in the scheduled charts")


def main():
    n, prime, root = 128, 5233184513, 3567123032
    assert fmpz(prime).is_prime() and pow(root, n, prime) == prime - 1
    result = select(n, prime, root)
    result["lower_bound"] = certify_through_six(n, prime, root)
    assert result["witness_energy"] == result["lower_bound"]["excluded_through"] + 1
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
