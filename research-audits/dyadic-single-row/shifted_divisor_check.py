"""Exact scalar and finite real-ideal checks for the unknown-divisor bound."""

from fractions import Fraction
from itertools import product
from math import isqrt


def main():
    degree = 256
    multiplicity = 64
    prime = 337
    assert all(prime % i for i in range(2, isqrt(prime) + 1))
    root = next(x for x in range(1, prime) if pow(x, 8, prime) == prime - 1)
    embeddings = (1, 3, 5, 7)
    table = [
        [(pow(root, u * j, prime) + pow(root, -u * j, prime)) % prime
         for j in range(1, 4)]
        for u in embeddings
    ]
    center = table[0][0]

    # The real field has degree four. Q=(p), g=1, D0=p, so Y=p^(1/4).
    gain = 2 * Fraction(multiplicity, degree) / 4 - Fraction(
        multiplicity * (multiplicity + 1), degree * (degree + 1)
    )
    assert gain == Fraction(127, 2056)
    assert Fraction(1, 4) - gain == Fraction(387, 2056) < Fraction(1, 5)
    # Check sqrt(2) <= (5/4)*p^gain by an integer comparison.
    a, b = gain.numerator, gain.denominator
    assert 2**b * 4 ** (2 * b) <= 5 ** (2 * b) * prime ** (2 * a)
    assert 2 > Fraction(25, 16)

    # In 1, phi_1, phi_2, phi_3 the squared distance is
    # (a0-center)^2 + 2*sum_j a_j^2. This exhausts the closed ball.
    tested = 0
    accepted = []
    for offset in product(range(-1, 2), repeat=4):
        energy = offset[0] ** 2 + 2 * sum(v * v for v in offset[1:])
        if energy > 2:
            continue
        tested += 1
        sites = [
            u for u, row in zip(embeddings, table)
            if (center + offset[0] + sum(v * z for v, z in zip(offset[1:], row)))
            % prime == 0
        ]
        if sites:
            accepted.append((offset, energy, sites))
    assert tested == 9 and len(accepted) == 4
    assert all(energy == 2 and len(sites) == 1 for _, energy, sites in accepted)
    assert {sites[0] for _, _, sites in accepted} == set(embeddings)
    print(f"Q(zeta_16)^+, p={prime}, primitive root={root}, center={center}")
    print(f"{tested} ball points, {len(accepted)} passing the unknown-divisor test")
    for entry in accepted:
        print(entry)
    print(f"Radius gain exponent {gain}; residual exponent {Fraction(1, 4)-gain}")


if __name__ == "__main__":
    main()
