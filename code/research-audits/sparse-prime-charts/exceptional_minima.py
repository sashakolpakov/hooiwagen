"""Certify two shortest shells and their norm-completion indices, over integers."""

from math import gcd, isqrt


def is_prime(value):
    return value >= 2 and all(value % j for j in range(2, isqrt(value) + 1))


def shifted(support, step, order):
    return tuple(sorted((position + step) % order for position in support))


def certify(degree, prime):
    order = 2 * degree
    assert is_prime(prime) and prime % order == degree - 1
    assert pow(5, (prime - 1) // 2, prime) == prime - 1
    # F_{p^2} has basis (1,r) with r^2=r+1.
    point = (1, 0)
    positions = {}
    for exponent in range(order):
        assert point not in positions
        positions[point] = exponent
        constant, linear = point
        point = (linear, (constant + linear) % prime)
    assert point == (1, 0) and positions[(prime - 1, 0)] == degree

    # Nonintegral words have denominator Pbar, of norm p^2.
    assert (prime**2) ** 12 < 2**degree
    # Every nonzero integral three-term word rotates to contain the signed unit 1.
    anchored = set()
    for (constant, linear), exponent in positions.items():
        complement = ((-1 - constant) % prime, (-linear) % prime)
        if complement in positions:
            triple = (0, exponent, positions[complement])
            assert len({j % degree for j in triple}) == 3
            anchored.add(tuple(sorted(triple)))

    probe = (0, 1, degree + 2)
    expected = {shifted(probe, -j, order) for j in probe}
    assert anchored == expected and len(anchored) == 3
    assert len({shifted(probe, j, order) for j in range(order)}) == order

    # For f=1+X-X^2, |N f|=L_{n/2}^2; L_{2k}=L_k^2-2 for even k.
    assert degree >= 4 and gcd(degree, 3) == 1 and degree & (degree - 1) == 0
    lucas, index = 3, 2
    while index < degree // 2:
        lucas = lucas * lucas - 2
        index *= 2
    assert lucas % prime == 0
    assert lucas**4 * 5**degree > 13**degree
    print(f"n={degree} p={prime} prime_ideal_norm={prime**2} "
          f"minimum_squared=3 signed_minima={order} "
          f"anchored_triples={sorted(anchored)} cofactor_ratio>13/5")


if __name__ == "__main__":
    certify(512, 34303)
    certify(1024, 21503)
