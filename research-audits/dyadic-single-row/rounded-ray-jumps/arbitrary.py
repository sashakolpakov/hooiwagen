"""Exact integral affine hull of strict roundings of an unshifted rational ray.

The input is an integer matrix given by its columns, signed integer velocities,
and an open rational parameter interval. No threshold cutoffs or random choices
are used. Space is polynomial in the binary input and the work is polynomial
by H. Iwaniec, On the problem of Jacobsthal, doi:10.1515/dema-1978-0121.
The result uses upper column Hermite normal form (SymPy).
"""

from dataclasses import dataclass
from fractions import Fraction
from math import ceil, floor, gcd
from operator import index

from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form


@dataclass(frozen=True)
class JumpHull:
    representative: tuple[int, ...]
    basis: tuple[tuple[int, ...], ...]
    private_witnesses: tuple[tuple[int, int], ...]  # (frequency, odd numerator)
    candidates_tested: int
    tail_frequency: int | None
    tail_incidences: int
    tail_thresholds: int


def _odd_numerators(frequency, left, right):
    """Odd a with left < a/(2*frequency) < right; lazy even on enormous inputs."""
    first = floor(2 * frequency * left) + 1
    if first % 2 == 0:
        first += 1
    return range(first, ceil(2 * frequency * right), 2)


def _column_hnf(generators, dimension):
    if not generators or not dimension:
        return ()
    matrix = Matrix(generators).T

    # A full-row-rank projection allows the modular HNF algorithm even when
    # the ambient lattice is rank deficient. The bottom row pivots agree with
    # the usual upper-column-HNF convention.
    reverse_rows = list(reversed(range(dimension)))
    pivot_indices = matrix[reverse_rows, :].T.rref()[1]
    if not pivot_indices:
        return ()
    rows = sorted(dimension - 1 - i for i in pivot_indices)
    projection = matrix[rows, :]
    cols = list(projection.rref()[1])
    minor = projection[:, cols]
    det_multiple = abs(int(minor.det()))
    projected_hnf = hermite_normal_form(projection, D=det_multiple)
    basis = matrix[:, cols] * minor.inv() * projected_hnf
    if any(entry.is_Integer is not True for entry in basis):
        raise ArithmeticError("Integral jump lattice projection failed to lift")
    return tuple(tuple(map(int, basis.col(j))) for j in range(basis.cols))


def arbitrary_hull(columns, slopes, left=0, right=1):
    """Return anchor + Z-span(basis) for M round(t*v) on strict open plateaus.

    columns[j] is the jth column of M. The endpoints can be negative and the
    interval can span many periods. All signed slopes, including zero and
    equal absolute slopes, are allowed; the matrix need not kill v. No
    individual-coordinate tie states are added at a simultaneous event.
    """
    columns = tuple(tuple(map(index, column)) for column in columns)
    slopes = tuple(map(index, slopes))
    if not columns or len(columns) != len(slopes):
        raise ValueError("Supply a nonempty list of columns and one slope per column")
    dimension = len(columns[0])
    if any(len(column) != dimension for column in columns):
        raise ValueError("Matrix columns must have the same dimension")
    left, right = Fraction(left), Fraction(right)
    if left >= right:
        raise ValueError("The open interval must have positive length")

    anchor = [0] * dimension
    groups = {}
    for column, slope in zip(columns, slopes):
        start = slope * left + Fraction(1, 2)
        first_value = floor(start) - int(slope < 0 and start.denominator == 1)
        for i, coefficient in enumerate(column):
            anchor[i] += first_value * coefficient
        if slope:
            total = groups.setdefault(abs(slope), [0] * dimension)
            sign = 1 if slope > 0 else -1
            for i, coefficient in enumerate(column):
                total[i] += sign * coefficient

    # A completely cancelled group has no effect even at a simultaneous jump.
    frequencies = sorted((f for f in groups if any(groups[f])), reverse=True)
    generators = []
    witnesses = []
    candidates_tested = 0
    tail_frequency = None
    tail_incidences = 0
    tail_thresholds = 0
    for position, f in enumerate(frequencies):
        # With a odd, a slower g collides exactly when f/gcd(f,g) divides a
        # and f and g have the same 2-adic valuation. Such a divisor exceeds 1.
        divisors = {f // gcd(f, g) for g in frequencies[position + 1:]
                    if (f & -f) == (g & -g)}
        for numerator in _odd_numerators(f, left, right):
            candidates_tested += 1
            if not any(numerator % divisor == 0 for divisor in divisors):
                # The actual jump differs from this generator by a sum of
                # previously generated (strictly higher-frequency) columns.
                generators.append(groups[f])
                witnesses.append((f, numerator))
                break
        else:
            tail_frequency = f
            # Pick one prime divisor of every divisor above, and also 2, only
            # in the proof. Iwaniec bounds the interval without a coprime
            # numerator by O((s log(2s))^2) for at most s primes. Therefore
            # f, and each remaining slower grid, has only polynomially many
            # events here. Enumerate them without needing the hidden constant.
            tail = {}
            for g in frequencies[position:]:
                for numerator in _odd_numerators(g, left, right):
                    tail_incidences += 1
                    time = Fraction(numerator, 2 * g)
                    change = tail.setdefault(time, [0] * dimension)
                    for i, coefficient in enumerate(groups[g]):
                        change[i] += coefficient
            tail_thresholds = len(tail)
            # Higher frequencies were already generated individually. These
            # residual tails are their integer differences from actual jumps.
            generators.extend(change for change in tail.values() if any(change))
            break

    return JumpHull(tuple(anchor), _column_hnf(generators, dimension),
                    tuple(witnesses), candidates_tested, tail_frequency,
                    tail_incidences, tail_thresholds)
