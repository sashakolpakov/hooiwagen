"""Exact degree-128 checks for the known anchor in HIDDEN_SPARSE_PROFILE_SVP.md.

Run: python3 experiments/hidden_sparse_profile.py
The quantum hidden-anchor discovery theorem is separate from this finite replay.
"""

from fractions import Fraction
from itertools import combinations, product


def grid_bounds(coefficients, kept, kappa):
    denominator = 32 * kept * kappa
    tail = 2 * sum(map(abs, coefficients[kept:]))
    error = tail
    for value in coefficients[:kept]:
        rounded = Fraction(round(value * denominator), denominator)
        error += 2 * abs(value - rounded)
    assert tail <= Fraction(1, 32 * kappa)
    assert error <= Fraction(1, 16 * kappa)
    return tail, error


def signed_correlation(coefficients, gap, n):
    if gap == n // 2:
        return 0
    if gap < n // 2:
        return coefficients[gap - 1]
    return -coefficients[n - gap - 1]


def pair_energy(coefficients, gap, sign_product, n):
    return 2 + 2 * sign_product * signed_correlation(coefficients, gap, n)


def filtered_pair(n, i, j, s, t):
    """3 times coefficient energy plus squared norm after convolution with six ones."""
    image = {}
    for start, sign in ((i, s), (j, t)):
        for offset in range(6):
            height = start + offset
            index = height % n
            image[index] = image.get(index, 0) + (sign if height < n else -sign)
    return 6 + sum(x * x for x in image.values())


def main():
    n, p, omega, kappa = 128, 257, 3, 3
    assert pow(omega, n, p) == p - 1 and p ** (4 * kappa) < 2**n
    dual_axis = [pow(omega, -j, p) for j in range(n)]
    coset_norms = set()
    for k in range(1, p):
        magnitudes = [min(k * a % p, -k * a % p) for a in dual_axis]
        assert sorted(magnitudes) == list(range(1, n + 1))
        coset_norms.add(Fraction(sum(a * a for a in magnitudes), p * p))
    assert coset_norms == {Fraction(2752, 257)} and min(coset_norms) > kappa
    print(f"n={n} index={p} fractional_cosets={p - 1} "
          f"fractional_coefficient_minimum={min(coset_norms)}")

    sparse = [Fraction(max(0, 6 - j), 9) for j in range(1, n // 2)]
    bias = [Fraction((-1)**j, 4 * n) if j > 5 else Fraction(0)
            for j in range(1, n // 2)]
    dense = [(99 * u + v) / 100 for u, v in zip(sparse, bias)]
    assert 1 - 2 * sum(map(abs, bias)) >= Fraction(3, 4)
    assert 99 * Fraction(1, 3) / 100 + Fraction(3, 400) > Fraction(1, 3)
    for name, coefficients in (("sparse", sparse), ("dense", dense)):
        tail, error = grid_bounds(coefficients, 5, kappa)
        print(f"{name} active_lags={sum(bool(a) for a in coefficients)} "
              f"paired_tail={tail} grid_error_upper_bound={error}")

    # The floor excludes all integer words of coefficient energy at least three,
    # and every signed monomial has normalized energy one for either profile.
    best = [Fraction(1), Fraction(1)]
    winners = [set(), set()]
    for i, j in combinations(range(n), 2):
        for s, t in product((-1, 1), repeat=2):
            physical = Fraction(filtered_pair(n, i, j, s, t), 9)
            gap, sign_product = j - i, s * t
            assert physical == pair_energy(sparse, gap, sign_product, n)
            bias_energy = pair_energy(bias, gap, sign_product, n)
            perturbed = (99 * physical + bias_energy) / 100
            assert perturbed == pair_energy(dense, gap, sign_product, n)
            for model, energy in enumerate((physical, perturbed)):
                if energy < best[model]:
                    best[model] = energy
                    winners[model].clear()
                if energy == best[model]:
                    winners[model].add((i, j, s, t))

    rotations = {(i, i + 1, s, -s)
                 for i in range(n - 1) for s in (-1, 1)}
    rotations.update((0, n - 1, s, s) for s in (-1, 1))
    assert winners[0] == winners[1] == rotations
    assert best == [Fraction(8, 9), Fraction(9, 10)]
    print(f"verified_signed_pairs={4 * n * (n - 1) // 2} "
          f"shortest_words={len(rotations)} sparse_original_minimum={best[0] * 9 * p*p} "
          f"sparse_anchor={9 * p*p} dense_normalized_minimum={best[1]}")


if __name__ == "__main__":
    main()
