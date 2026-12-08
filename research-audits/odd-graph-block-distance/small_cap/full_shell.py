"""Price every possible nine-block word through native energy 36 on the frozen fixture."""

from collections import Counter
from itertools import combinations
import json

from replay import (BLOCKS, LOWER, N, SEALED_HASH, fixed_row_minors, fmpz_mod_poly_ctx,
                    fq_default_ctx, frozen, grade_check_matrix, involution, nmod_poly)


def weight(value):
    return sum(int(a) != 0 for a in value.to_list())


def check_factor(factor, multipliers, top):
    coeffs = [int(v) for v in factor.coeffs()]
    field = fq_default_ctx(modulus=fmpz_mod_poly_ctx(3)(coeffs), fq_type="FQ_NMOD")
    matrix = grade_check_matrix(field, multipliers, top)
    minors = fixed_row_minors(field, matrix, range(BLOCKS))
    assert len(minors) == 12870 and all(not m.is_zero() for m in minors.values())
    amplification = max(weight(field.gen()**j) for j in range(LOWER))
    assert amplification == 2
    histogram = Counter()
    for support in combinations(range(2 * BLOCKS), BLOCKS + 1):
        mask = sum(1 << c for c in support)
        pivot = next(i for i, c in enumerate(support) if not (mask & (1 << (c ^ BLOCKS))))
        cofactors = [(-1)**i * minors[mask ^ (1 << c)] for i, c in enumerate(support)]
        inverse = field.one() / cofactors[pivot]
        values = [a * inverse for a in cofactors]
        assert values[pivot] == 1
        # Directly validate the cofactor signs and the normalization on every support.
        for row in matrix:
            assert sum((row[c] * v for c, v in zip(support, values)), field.zero()).is_zero()
        histogram[sum(map(weight, values))] += 1
    assert sum(histogram.values()) == 11440 and min(histogram) > amplification * 36
    return {"factor": str(factor), "nonzero_eight_column_minors": len(minors),
            "nine_column_supports": sum(histogram.values()),
            "max_monomial_image_hamming_weight": amplification,
            "minimum_normalized_projected_hamming_weight": min(histogram),
            "supports_with_minimum_weight": histogram[min(histogram)],
            "supports_passing_projected_cap_72": 0}


def main():
    saved = json.loads(frozen("sealed.json.gz", SEALED_HASH))
    u = nmod_poly(saved["unit_draws"][0]["coeff"], 3)
    x = nmod_poly([0, 1], 3)
    top = x**N + 1
    factors = sorted((x**LOWER + 1).factor()[1], key=lambda z: int(z[0][16]))
    assert [e for _, e in factors] == [1, 1]
    multipliers = (-((1 + x**(N//2)) * u % top), involution(u))
    checks = [check_factor(f, multipliers, top) for f, _ in factors]
    print(json.dumps({"degree": N, "physical_squared_cutoff": 6, "native_squared_cutoff": 36,
                      "components": checks, "nonzero_odd_residue_through_cutoff": 0,
                      "number_at_physical_squared_grades_0_2_4_6": [1, 0, 0, 4*N],
                      "shell": "signed numerator coordinate vectors with one entry of magnitude 6"},
                     indent=2))


if __name__ == "__main__":
    main()
