"""Exact trellis widths and a checkerboard CVP baseline for the P2 P3 example."""

from fractions import Fraction
from itertools import accumulate
from math import lcm, prod
from operator import mul
from pathlib import Path
from runpy import run_path
from statistics import median
from time import perf_counter

from flint import fmpz_mat


def minimal_trellis_sizes(basis, order):
    dimension = len(order)
    rows = [[basis[i, j] for j in order] for i in range(dimension)]
    ordered = fmpz_mat(rows)
    # Trailing rows of an upper triangular row HNF generate exactly
    # the lattice words supported on that suffix.
    future = ordered.hnf()
    past_reversed = fmpz_mat([row[::-1] for row in rows]).hnf()
    past_diagonal = [int(past_reversed[i, i]) for i in reversed(range(dimension))]
    future_diagonal = [int(future[i, i]) for i in range(dimension)]
    covolume = prod(future_diagonal)
    prefix = list(accumulate(past_diagonal, mul, initial=1))
    suffix = list(reversed(list(accumulate(reversed(future_diagonal), mul, initial=1))))
    inverse = ordered.inv()
    periods = [lcm(*(int(inverse[i, j].q) for j in range(dimension)))
               for i in range(dimension)]

    def index(volume):
        quotient, remainder = divmod(volume, covolume)
        assert remainder == 0
        return quotient

    cuts = [index(prefix[i] * suffix[i]) for i in range(dimension + 1)]
    branches = [index(prefix[i] * periods[i] * suffix[i + 1])
                for i in range(dimension)]
    return cuts, branches


def parity_and_prime_three(n):
    h = n // 4
    # u0+u2+2u3 = u1+2u2+2u3 = 0 mod 3 for each F_9 block.
    generators = [(3, 0, 0, 0), (0, 3, 0, 0), (-1, -2, 1, 0), (-2, -2, 0, 1)]
    rows = []
    for j in range(h):
        for generator in generators:
            row = [0] * n
            row[j::h] = generator
            rows.append(row)
    # Intersect the block product with the global even-sum condition.
    odd = rows[0]
    rows = [[a - b for a, b in zip(row, odd)] if sum(row) % 2 else row for row in rows]
    rows[0] = [2 * a for a in odd]
    return fmpz_mat(rows)


def multiply_generator(values, conjugate=False):
    """Multiply by 1 + xi + xi^3, or its conjugate, in the negacyclic power basis."""
    n = len(values)
    result = list(values)
    direction = -1 if conjugate else 1
    for shift in (n // 4, 3 * (n // 4)):
        for i, value in enumerate(values):
            j = i + shift
            result[j % n] += direction * value if j < n else -direction * value
    return result


def checkerboard_cvp(nums, den):
    transformed = multiply_generator(nums, conjugate=True)
    scale = 3 * den
    rounded = [(2 * u + scale) // (2 * scale) for u in transformed]
    residuals = [u - scale * x for u, x in zip(transformed, rounded)]
    half = [i for i, r in enumerate(residuals) if 2 * abs(r) == scale]
    ties = 2**(len(half) - 1) if half else 1
    if sum(rounded) % 2:
        largest = max(map(abs, residuals))
        best = [i for i, r in enumerate(residuals) if abs(r) == largest]
        i = best[0]
        rounded[i] += 1 if residuals[i] >= 0 else -1
        if not half:
            ties = len(best) if largest else 2 * len(best)
    word = multiply_generator(rounded)
    score = sum((den * x - u)**2 for x, u in zip(word, nums))
    return word, Fraction(score, den**2), ties


def time_decoders():
    source = Path(__file__).resolve().parents[1] / "manuscript/dyadic-decoding/mixed_width.py"
    reference = run_path(str(source))
    n = 1024
    nums, den = reference["sample_target"](n)
    # An odd integral center in D_n coordinates has 2n closest points.
    _, squared, count = checkerboard_cvp(multiply_generator([1] + [0] * (n-1)), 1)
    assert squared == 3 and count == 2 * n
    timings = []
    for solve in (checkerboard_cvp, reference["decode"]):
        runs = []
        for _ in range(7):
            start = perf_counter()
            result = solve(nums, den)
            runs.append(perf_counter() - start)
        assert reference["belongs"](result[0])
        timings.append((result, median(runs)))
    (fast, fast_time), (direct, direct_time) = timings
    assert fast[1] == direct[1] == Fraction(237820, 961)
    print(f"degree={n} squared_distance={fast[1]} nearest_points={fast[2]} "
          f"checkerboard_median={fast_time:.6f}s trellis_median={direct_time:.6f}s")


if __name__ == "__main__":
    print("degree | natural peak (exact) | bit-reversed peak | total bit-reversed branches")
    for degree in (4, 8, 16, 32, 64, 128):
        basis = parity_and_prime_three(degree)
        natural = list(range(degree))
        width = degree.bit_length() - 1
        reversed_bits = sorted(natural, key=lambda i: int(f"{i:0{width}b}"[::-1], 2))
        straight, _ = minimal_trellis_sizes(basis, natural)
        grouped, branches = minimal_trellis_sizes(basis, reversed_bits)
        assert straight[degree // 2] == max(straight) == 2 * 9**(degree // 4)
        assert max(grouped) == 18
        print(f"{degree} | {max(straight)} | {max(grouped)} | {sum(branches)}")
    time_decoders()
