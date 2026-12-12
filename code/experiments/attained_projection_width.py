"""Verify the margins and a two-place direction for the projection-width bound."""

from flint import arb, ctx, fmpz


def theta_exponent(z, rate):
    two = arb(2)
    return (1 + 2 * z + 2 * z**4 / (1 - z**5)).log() / two.log() - (
        rate * z.log() / two.log()
    )


def asymptotic_tests():
    ctx.prec = 200
    s = arb(2) / 5
    x = arb(5) / 6
    rho = arb(23) / 500
    entropy = (1 + rho) * (1 + rho).log() - rho * rho.log()
    limit = 2 * (rho * (1 + rho)).sqrt() / (1 + 2 * rho)
    assert limit > s + arb(1) / 1000
    packing_gain = x * (-2 * entropy).exp()
    small_rate = arb(343) / 10000
    small_theta = theta_exponent(1 / arb(57), small_rate)
    assert small_theta < arb(249822) / 1000000
    factor = 2 * arb.pi() * arb(1).exp() * packing_gain
    two_place_growth = factor * small_rate * (arb(599) / 200)
    all_direction_growth = factor * 2 * (arb(32) / 1000) * (arb(41) / 25)
    high_theta = theta_exponent(1 / arb(8), arb(15) / 100)
    assert two_place_growth > arb(10025) / 10000
    assert all_direction_growth > 1 and (arb(41) / 25) ** 2 < arb(1).exp()
    assert high_theta < 1 and arb(15) / 100 > 4 * arb(32) / 1000
    print(
        "spherical spectral margin, effective packing factor", limit - s, packing_gain
    )
    top_theta = theta_exponent(arb(14) / 25, arb(86) / 100)
    semistable_growth = factor * 2 * (arb(53) / 1000)
    assert top_theta < arb(1939) / 1000
    assert semistable_growth > arb(1034) / 1000
    assert arb(86) / 100 > 16 * arb(53) / 1000
    print("three native theta exponents", small_theta, high_theta, top_theta)
    print("semistable all-projections growth margin", semistable_growth - 1)
    print(
        "two-place and arbitrary-direction growth margins",
        two_place_growth - 1,
        all_direction_growth - 1,
    )


def native_example():
    n, p, omega = 64, 4481, 3107
    degree = n // 2
    assert fmpz(p).is_prime() and pow(omega, n, p) == p - 1
    theta = pow(omega, 2, p)
    first = (1 - theta) % p
    second = (1 - pow(theta, -1, p)) % p
    assert first == omega and second == (-pow(omega, -1, p)) % p
    # For h=3-Y-Y^{-1}, its norm is 2 plus the sum of the m-th powers
    # of the reciprocal roots of T^2-3T+1.
    previous, power_sum = 2, 3
    for _ in range(2, degree + 1):
        previous, power_sum = power_sum, 3 * power_sum - previous
    norm_h = 2 + power_sum
    assert norm_h == 23725150497409
    assert 3**degree * norm_h > 5**degree * p
    assert 25**degree * norm_h < 41**degree * p**2
    assert (omega**2 + omega - 1) % p == 0
    signed_units = {s * pow(omega, i, p) % p for i in range(n) for s in (-1, 1)}
    assert len(signed_units) == 2 * n and 0 not in signed_units
    print(
        "degree, prime, root, both readings, height power",
        n,
        p,
        omega,
        first,
        second,
        norm_h,
    )


if __name__ == "__main__":
    asymptotic_tests()
    native_example()
