"""Check the two discriminant coordinates of the 659-bit reconstruction fixture.

Run with python3 -B. The companion reconstruction script uses python-flint and
PARI/GP. All neighbor bases below are constructed from its recovered prime row.
"""

from fractions import Fraction

from flint import fmpz_mat

from check_smaller_prime_metric_recovery import (
    add_multiple, axes, babai_residual, centered_lift, dot, exact_first_shell,
    gram_schmidt, lll_rows, planted_public_check, recover_chart, residue_kernel,
)


def rotate(word):
    result = []
    for start in range(0, len(word), 4):
        lane = word[start : start + 4]
        result.extend([-lane[-1], *lane[:-1]])
    return result


def main():
    chart = recover_chart(planted_public_check())
    q = chart.cofactor
    a = pow(chart.site, -1, q)
    v = [label * pow(a, j, q) % q for label in chart.smaller_row() for j in range(4)]
    pivot = 8
    unit = axes(12)[pivot]
    norm = dot(v, v)
    assert norm % q == 0 and dot(v, unit) == 1
    twist = norm // q * pow(2, -1, q) % q
    scaled_isotropic = add_multiple(v, unit, -q * twist)
    assert dot(scaled_isotropic, scaled_isotropic) % q**2 == 0
    assert dot(scaled_isotropic, unit) % q == 1

    kernel = residue_kernel(v, pivot, q)
    scaled_neighbor = lll_rows([[q * x for x in row] for row in kernel] + [scaled_isotropic])
    assert abs(int(fmpz_mat(scaled_neighbor).det())) == q**12
    minimum, neighbor_shell = exact_first_shell(scaled_neighbor)
    assert minimum == q**2 and len(neighbor_shell) == 8
    _, lengths, _ = gram_schmidt(scaled_neighbor)
    decoding_radius_squared = min(lengths) / (4 * q**2)
    assert decoding_radius_squared == Fraction(1, 8)

    # The whole physical eligibility cap, including the recovered metric error,
    # lies strictly inside the neighbor's nearest-plane radius.
    cap_factor = 12 * Fraction(100 * q + 1, 100 * q - 1)
    assert (cap_factor / decoding_radius_squared)**6 < q

    scaled_dual = lll_rows(axes(12, q) + [centered_lift(chart, 1)])
    grade, first_shell = exact_first_shell(scaled_dual)
    assert grade % q == 0
    numerator = grade // q
    labels = set()
    for word in first_shell:
        pairing = dot(word, scaled_isotropic)
        assert pairing % q == 0
        first = pairing // q % q
        second = word[pivot] % q
        assert first and second
        assert numerator == 2 * first * second % q
        assert centered_lift(chart, second) == word
        target = [q * first * x for x in unit]
        assert tuple(babai_residual(scaled_neighbor, target)) == word
        labels.add((first, second))
        rotation = word
        for j in range(1, 4):
            rotation = rotate(rotation)
            correlation = dot(word, rotation)
            assert correlation % q == 0
            correlation //= q
            residue = first * second * (pow(a, j, q) + pow(a, -j, q)) % q
            assert correlation % q == residue and 2 * abs(correlation) <= numerator

    assert len({x for x, _ in labels}) == len({y for _, y in labels}) == len(first_shell) == 8
    print(f"Neighbor minimum {Fraction(minimum, q*q)}, {len(neighbor_shell)} unit vectors")
    print(f"Squared nearest-plane radius {decoding_radius_squared} covers the physical cap")
    print(f"Each coordinate recovers all eight words. Common grade numerator {numerator}")


if __name__ == "__main__":
    main()
