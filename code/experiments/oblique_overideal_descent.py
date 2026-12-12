"""Verify the two coefficient-lattice bounds for the degree-64 defect."""

from math import isqrt


def least_coset_numerator(modulus, coefficients, squared_lengths):
    """Center the orthogonal coordinates in each nonzero additive coset."""
    return min(
        sum(
            weight * min(residue, modulus - residue) ** 2
            for coefficient, weight in zip(coefficients, squared_lengths, strict=True)
            for residue in [(multiple * coefficient) % modulus]
        )
        for multiple in range(1, modulus)
    )


def replay():
    prime = 257
    root = 9
    assert all(prime % factor for factor in range(2, isqrt(prime) + 1))
    assert pow(root, 64, prime) == prime - 1

    child_root = root**2 % prime
    coefficients = [pow(child_root, -h, prime) for h in range(32)]
    child_bound = least_coset_numerator(prime, coefficients, [1] * 32)
    assert child_bound == 155742 and child_bound > prime**2

    modulus = prime**2
    root_lift = 63745
    assert root_lift % prime == root
    assert pow(root_lift, 64, modulus) == modulus - 1
    fixed_coordinates = [2] + [
        (pow(root_lift, -h, modulus) + (-1) ** h * pow(root_lift, h, modulus)) % modulus
        for h in range(1, 32)
    ]
    relative_bound = least_coset_numerator(modulus, fixed_coordinates, [1] + [2] * 31)
    assert relative_bound == 8479502718 and relative_bound > modulus**2

    print(f"child_nonintegral_cosets={prime - 1} least_squared={child_bound}/{prime**2}")
    print(f"relative_nonintegral_cosets={modulus - 1} least_squared={relative_bound}/{modulus**2}")
    print(f"overideal_index={prime} minimum_squared={4 * prime} minimum_count=128")


if __name__ == "__main__":
    replay()
