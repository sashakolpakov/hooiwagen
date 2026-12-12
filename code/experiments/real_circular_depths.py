"""Audit the real circular unit quotient modulo powers of two using python-flint."""

import argparse
import itertools
import json
from functools import lru_cache

from flint import fmpz_poly


def check(real_degree, precision):
    """Compute the filtration from the actual global circular generators."""
    if real_degree < 2 or real_degree & (real_degree - 1):
        raise ValueError("real degree must be a power of two at least two")
    if precision < 1:
        raise ValueError("precision must be positive")

    modulus = 1 << precision
    ramification_cutoff = real_degree * precision
    uniformizer = fmpz_poly([0, 1])
    real_generator = 2 - uniformizer
    minpoly = real_generator
    while minpoly.degree() < real_degree:
        minpoly = minpoly**2 - 2

    def reduce_polynomial(polynomial):
        remainder = polynomial % minpoly
        return tuple(int(remainder[index]) % modulus for index in range(real_degree))

    one = reduce_polynomial(fmpz_poly([1]))

    def multiply(left, right):
        return reduce_polynomial(fmpz_poly(list(left)) * fmpz_poly(list(right)))

    @lru_cache(maxsize=None)
    def depth(element):
        current = ramification_cutoff
        for index, (actual, expected) in enumerate(zip(element, one)):
            coefficient = (actual - expected) % modulus
            if coefficient:
                twos = (coefficient & -coefficient).bit_length() - 1
                current = min(current, index + real_degree * twos)
        return current

    def pivot_basis(generators):
        active = set(generators) - {one}
        pivots = {}
        while active:
            pivot = min(active, key=lambda unit: (depth(unit), unit))
            pivot_depth = depth(pivot)
            if pivot_depth < 1 or pivot_depth >= ramification_cutoff:
                raise ArithmeticError("unexpected filtration depth")
            pivots[pivot_depth] = pivot
            active.remove(pivot)
            active = {
                multiply(unit, pivot) if depth(unit) == pivot_depth else unit
                for unit in active
            }
            active.add(multiply(pivot, pivot))
            active.discard(one)
            if any(depth(unit) <= pivot_depth for unit in active):
                raise ArithmeticError("cancellation failed to reach a deeper digit")
        return pivots

    def belongs(element, pivots):
        while element != one:
            pivot = pivots.get(depth(element))
            if pivot is None:
                return False
            element = multiply(element, pivot)
        return True

    # (X^((b-1)/2)+...+X^(-(b-1)/2)), b odd. Every conjugated
    # geometric sum is a ratio of two of these up to an overall sign.
    circular_generators = {reduce_polynomial(fmpz_poly([-1]))}
    centered_sum = fmpz_poly([1])
    previous, current = fmpz_poly([2]), real_generator
    for _ in range(1, 2 * real_degree):
        centered_sum = (centered_sum + current) % minpoly
        circular_generators.add(reduce_polynomial(centered_sum))
        previous, current = current, (real_generator * current - previous) % minpoly

    circular_pivots = pivot_basis(circular_generators)
    five = reduce_polynomial(fmpz_poly([5]))
    full_pivots = pivot_basis(circular_generators | {five})
    depths = set(range(1, ramification_cutoff))
    missing = depths - set(circular_pivots)
    if missing != {layer * real_degree for layer in range(2, precision)}:
        raise AssertionError((real_degree, precision, sorted(missing)))
    if set(full_pivots) != depths:
        raise AssertionError("adjoining five does not span the unit group")

    # Independently sift powers of five using the original circular pivots.
    residue = five
    exponent = 1
    while not belongs(residue, circular_pivots):
        residue = multiply(residue, residue)
        exponent *= 2
    if exponent != 1 << max(0, precision - 2):
        raise AssertionError("incorrect order of five modulo circular units")
    if ramification_cutoff <= 8:
        for element in itertools.product(range(modulus), repeat=real_degree):
            if element[0] & 1 and not belongs(element, full_pivots):
                raise AssertionError("failed on an explicitly enumerated unit")
    return {
        "real_degree": real_degree,
        "precision": precision,
        "missing_circular_depths": sorted(missing),
        "unit_group_log2_size": len(full_pivots),
        "order_of_five_mod_circulars": exponent,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degrees", type=int, nargs="+", default=[2, 4, 8, 16])
    parser.add_argument("--precisions", type=int, nargs="+", default=[1, 2, 3, 4, 5, 6, 8])
    args = parser.parse_args()
    checks = [check(degree, precision) for degree in args.degrees for precision in args.precisions]
    print(json.dumps({"checked": len(checks), "cases": checks}, indent=2))


if __name__ == "__main__":
    main()
