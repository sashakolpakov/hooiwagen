"""Read a degree-16 native minimum from a translated phase of a sheared LLL row.

The input was chosen after exploratory trials. The shear and the source rule
are fixed before the search. Direct inverse shear gives the same candidate.
This replay measures an improvement over the original LLL rows and their
signed pairs. Coverage of minima by sheared rows on general inputs is open.

Run with python-flint and NumPy from the repository root:
    python experiments/packed_phase_shear.py
"""

import json
from itertools import combinations

from flint import fmpz_mod_poly_ctx

from folded_anchor_windows import energy, evaluate, first_in_ball, native_basis, reduce_rows
from real_slope_cut_join import physical_real, real_coordinate_matrix
from multiplicative_gaussian_replay import rotate


def shear_part(word, split):
    """For word = a+Xb with real a,b, return X a."""
    a = (word @ split)[:len(word) // 2]
    return list(map(int, rotate(physical_real(a.tolist()), 1)))


def packed_readout(source, prime, omega, tag, level, exponent):
    """Compute the normalized phase and recover both real digits from it."""
    n = len(source)
    m = n // 2
    modulus = level**2
    # Working modulo 2L² retains at least the required two extra pi-digits.
    ring = fmpz_mod_poly_ctx(2 * modulus)
    x = ring([0, 1])
    relation = x**n + 1
    one = ring([1])

    def conjugate(word):
        return [word[0]] + [-v for v in word[:0:-1]]

    def relative_phase(word):
        numerator = (ring(word) * ring(conjugate(base))) % relation
        denominator = (ring(conjugate(word)) * ring(base)) % relation
        # A unit to the n-th power is 1 mod 2, and each squaring doubles
        # the integer modulus on which that identity holds.
        inverse = denominator.pow_mod(n * modulus - 1, relation)
        assert (denominator * inverse) % relation == one
        return (numerator * inverse) % relation

    base = [tag, 1] + [0] * (n - 2)
    center = list(base)
    center[0] += modulus * (-evaluate(base, omega, prime) * pow(modulus, -1, prime) % prime)
    lifted = [c + level * g for c, g in zip(center, source)]
    assert evaluate(source, omega, prime) == evaluate(center, omega, prime) == 0
    assert evaluate(lifted, omega, prime) == 0
    phase = relative_phase(lifted).pow_mod(exponent, relation)

    # (1-phase) |tag+X|² = L (X-X^-1) r mod L² (X-X^-1).
    # The integral multiplier below equals 2/(X-X^-1).
    twice_inverse_delta = ring([-(i % 2) for i in range(n)])
    delta = x + x**(n - 1)
    assert (twice_inverse_delta * delta) % relation == 2 * one
    numerator = ((one - phase) * ring(base) * ring(conjugate(base))
                 * twice_inverse_delta) % relation
    residues = [int(numerator[i]) for i in range(n)]
    assert all(value % (2 * level) == 0 for value in residues)
    digits = [value // (2 * level) for value in residues]
    assert digits[m] == 0 and all((digits[i] + digits[-i]) % level == 0
                                  for i in range(1, m))
    r = [(value + level // 2) % level - level // 2 for value in digits[:m]]
    a = [(value + tag // 2) % tag - tag // 2 for value in r]
    b = [(ai - ri) // tag for ai, ri in zip(a, r)]
    word = [u + v for u, v in zip(physical_real(a), rotate(physical_real(b), 1))]

    # Check the phase against the decoded word modulo L² pi². Multiplying
    # by 2/delta lets us check this precision inside the ring modulo 2L².
    target = [c + level * v for c, v in zip(center, word)]
    assert ((relative_phase(target) - phase) * twice_inverse_delta) % relation == ring([])
    return word


def replay():
    n, prime, omega = 16, 4166689, 3129791
    assert pow(omega, n, prime) == prime - 1
    basis = native_basis(n, prime, omega)
    native = reduce_rows(basis, .99)
    incumbent = min(map(energy, native))
    bound = incumbent - 1
    tag = 1 << (2 * bound).bit_length()
    level = tag**2
    assert tag > 2 * bound and level > 2 * (tag + 1) * bound
    exponent = (1 + tag) * pow(prime, -1, level) % level
    split = real_coordinate_matrix(n)
    sheared = [[v + w for v, w in zip(row, shear_part(row, split))] for row in basis]
    source_rows = reduce_rows(sheared, .99)

    first = None
    for row_number, row in enumerate(source_rows, start=1):
        source = [prime * value for value in row]
        word = packed_readout(source, prime, omega, tag, level, exponent)
        candidate_energy = energy(word)
        if 0 < candidate_energy <= bound and evaluate(word, omega, prime) == 0:
            direct = [v - w for v, w in zip(row, shear_part(row, split))]
            assert word == direct
            first = {"row_number": row_number, "foreign_row": row,
                     "foreign_row_energy": energy(row),
                     "foreign_row_residue": evaluate(row, omega, prime),
                     "witness": word, "energy": candidate_energy}
            break
    assert first is not None

    pair_minimum = min(energy([x + sign * y for x, y in zip(a, b)])
                       for a, b in combinations(native, 2) for sign in (-1, 1))
    smaller, nodes = first_in_ball(native, first["energy"] - 1)
    assert smaller is None
    assert first["foreign_row_residue"] != 0
    assert first["energy"] == 14 < incumbent == pair_minimum == 15
    return {"input": [n, prime, omega], "lll_incumbent": incumbent,
            "signed_pair_minimum": pair_minimum, "bound": bound,
            "tag": tag, "level": level, "native_anchor_multiplier": prime,
            "relative_phase_exponent": exponent, "first_improvement": first,
            "original_lower_shell_nodes": nodes, "certified_minimum": first["energy"]}


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
