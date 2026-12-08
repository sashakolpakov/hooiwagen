"""Exact integer affine hull of strict rounded cells on a hierarchical line.

Pass the integer columns of M, signed integer slopes v, and rational endpoints
to hierarchical_hull(columns, slopes, left, right). The result represents the
coset representative + Z-span(basis); each member of basis is a column vector.
Run this file directly for exhaustive small comparisons and the large ideal test.
Requires Python 3 and python-flint.
"""

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product
from math import ceil, floor, gcd
from operator import index

from flint import fmpz_mat


@dataclass(frozen=True)
class JumpHull:
    representative: tuple
    basis: tuple
    fast_witnesses: tuple
    slow_events: int
    witness_probes: int


def integer_basis(generators, dimension):
    """Canonical row HNF applied to the transposed column family."""
    if not generators:
        return ()
    rows = fmpz_mat(len(generators), dimension, [x for g in generators for x in g])
    return tuple(tuple(map(int, row)) for row in rows.hnf().tolist() if any(row))


def decoded(columns, slopes, t):
    rounded = [floor(t * v + Fraction(1, 2)) for v in slopes]
    return tuple(sum(a * b for a, b in zip(row, rounded)) for row in zip(*columns))


def threshold_indices(f, left, right):
    """Integers j in [start, stop) with left < (2j+1)/(2f) < right."""
    start = floor(f * left - Fraction(1, 2)) + 1
    stop = ceil(f * right - Fraction(1, 2))
    return start, stop


def hits(frequency, t):
    value, remainder = divmod(2 * frequency * t.numerator, t.denominator)
    return not remainder and value % 2 == 1


def hierarchical_hull(columns, slopes, left, right):
    """Return the integer hull on the open interval (left, right).

    A fast group must have a jump private from all slower groups among its
    first m+1 events, where m counts distinct nonzero frequencies. This is
    guaranteed for successive frequency ratios greater than m+1. The routine
    checks each witness directly; a missing witness raises ValueError.
    """
    columns = tuple(tuple(map(index, col)) for col in columns)
    slopes = tuple(map(index, slopes))
    left, right = Fraction(left), Fraction(right)
    if not columns or len(columns) != len(slopes) or left >= right:
        raise ValueError("expected a nonempty column family and left < right")
    dimension = len(columns[0])
    if not dimension or any(len(c) != dimension for c in columns):
        raise ValueError("columns must have equal positive length")

    groups = {}
    for column, v in zip(columns, slopes):
        if v:
            group = groups.setdefault(abs(v), [0] * dimension)
            sign = 1 if v > 0 else -1
            for j, value in enumerate(column):
                group[j] += sign * value
    frequencies = sorted(groups, reverse=True)
    first = right
    ranges = {}
    for f in frequencies:
        start, stop = ranges[f] = threshold_indices(f, left, right)
        if start < stop:
            first = min(first, Fraction(2 * start + 1, 2 * f))
    base = decoded(columns, slopes, (left + first) / 2)

    generators, fast_witnesses = [], []
    slow_events = set()
    probes = 0
    m = len(frequencies)
    for i, f in enumerate(frequencies):
        start, stop = ranges[f]
        if (right - left) * f <= 4 * (m + 1):
            slow_events.update(Fraction(2 * j + 1, 2 * f) for j in range(start, stop))
            continue

        for j in range(start, min(stop, start + m + 1)):
            probes += 1
            t = Fraction(2 * j + 1, 2 * f)
            if not any(hits(g, t) for g in frequencies[i + 1:]):
                # Subtract the previously certified groups at this very jump.
                generators.append(groups[f])
                fast_witnesses.append((f, t))
                break
        else:
            raise ValueError(f"could not certify a private fast jump for {f}")

    for t in sorted(slow_events):
        joined = [groups[f] for f in frequencies if hits(f, t)]
        generators.append(tuple(map(sum, zip(*joined))))

    return JumpHull(base, integer_basis(generators, dimension), tuple(fast_witnesses),
                    len(slow_events), probes)


def literal_hull(columns, slopes, left, right):
    """Independent small check: enumerate adjacent open plateaus and subtract."""
    endpoints = {left, right}
    for v in slopes:
        if v:
            f = abs(v)
            for j in range(floor(f * left) - 1, ceil(f * right) + 1):
                t = Fraction(2 * j + 1, 2 * f)
                if left < t < right:
                    endpoints.add(t)
    times = sorted(endpoints)
    states = [decoded(columns, slopes, (a + b) / 2) for a, b in zip(times, times[1:])]
    differences = [tuple(b - a for a, b in zip(x, y)) for x, y in zip(states, states[1:])]
    return states[0], integer_basis(differences, len(columns[0]))


def check_small():
    grid = tuple(Fraction(i, 6) for i in range(-3, 4))
    matrices = (((1, 0, 0), (0, 1, 0), (0, 0, 1)), ((2, -1), (-1, 2), (3, 1)))
    exhaustive = 0
    for slopes in product(range(-2, 3), repeat=3):
        for left, right in combinations(grid, 2):
            for columns in matrices:
                actual = hierarchical_hull(columns, slopes, left, right)
                assert (actual.representative, actual.basis) == literal_hull(
                    columns, slopes, left, right)
                exhaustive += 1

    hierarchical, fast, slow = 0, 0, 0
    for absolute in ((1, 17, 289), (2, 32, 512), (2, 2, 32, 512)):
        columns = tuple((j + 1, 1 - j, (j % 2) * 3) for j in range(len(absolute)))
        for signs in product((-1, 1), repeat=len(absolute)):
            slopes = [s * f for s, f in zip(signs, absolute)]
            for left, right in ((Fraction(-1, 2), Fraction(1, 2)),
                                (Fraction(1, 32), Fraction(5, 64)),
                                (Fraction(-7, 13), Fraction(-1, 6))):
                actual = hierarchical_hull(columns, slopes, left, right)
                assert (actual.representative, actual.basis) == literal_hull(
                    columns, slopes, left, right)
                hierarchical += 1
                fast += len(actual.fast_witnesses)
                slow += actual.slow_events
    assert fast and slow

    # The isolated half-up value at 1/2 would be 1; both strict cells give 0.
    seam = hierarchical_hull(((1,), (1,)), (1, -1), 0, 1)
    assert seam.representative == (0,) and seam.basis == ()
    return exhaustive, hierarchical, fast, slow


def union_event_count(frequencies, left, right):
    """Fixture-only exact inclusion-exclusion on the distinct frequencies."""
    total = 0
    for size in range(1, len(frequencies) + 1):
        for subset in combinations(frequencies, size):
            g = gcd(*subset)
            if all((f // g) % 2 for f in subset):
                start, stop = threshold_indices(g, left, right)
                total += (1 if size % 2 else -1) * (stop - start)
    return total


def check_ideal():
    n, a, radix = 8, 3, 2**20
    q = a**n + 1
    units = [tuple(int(i == j) for i in range(n)) for j in range(n)]
    u = []
    for j, e in enumerate(units):
        shift = units[j + 1] if j + 1 < n else tuple(-x for x in units[0])
        u.append(tuple(a * x - y for x, y in zip(e, shift)))
    z = [radix**(j + 1) for j in range(n)]
    b = tuple(units[0][i] + sum(u[j][i] * z[j] for j in range(n)) for i in range(n))
    columns = [b, *u]
    slopes = (q, *(-q * z[j] - a**(n - 1 - j) for j in range(n)))
    assert all(sum(x * v for x, v in zip(row, slopes)) == 0 for row in zip(*columns))
    assert gcd(*slopes) == 1
    assert integer_basis(columns, n) == tuple(units)
    left, right = Fraction(7, 4 * q), Fraction(9, 4 * q)
    hull = hierarchical_hull(columns, slopes, left, right)
    assert hull.basis == integer_basis(u, n)
    assert abs(int(fmpz_mat(hull.basis).det())) == q

    def residue(x):
        return sum(c * a**j for j, c in enumerate(x)) % q

    assert residue(hull.representative) == 2
    # The coefficient norm through one consists of 0 and the 2n signed axes.
    cap_one = [(0,) * n] + [tuple(s * x for x in e) for e in units for s in (-1, 1)]
    assert all(residue(x) != 2 for x in cap_one)
    # Check that this exclusion is specific to the selected interval. Recover
    # the exact parameter of each low word from an integer preimage and verify
    # its strict rounding in the full period. Adding a period leaves Mx fixed.
    u_matrix = fmpz_mat(u).transpose()
    squared_period = sum(v * v for v in slopes)
    for y in cap_one:
        first_coordinate = residue(y)
        tail = u_matrix.solve(fmpz_mat([[yi - first_coordinate * bi] for yi, bi in zip(y, b)]))
        assert all(tail[j, 0].denominator == 1 for j in range(n))
        lift = (first_coordinate, *(int(tail[j, 0]) for j in range(n)))
        t = Fraction(sum(x * v for x, v in zip(lift, slopes)), squared_period)
        t -= floor(t + Fraction(1, 2))
        assert not any(hits(abs(f), t) for f in slopes)
        assert decoded(columns, slopes, t) == y
    witness_t = Fraction(2, q)
    assert not any(hits(abs(f), witness_t) for f in slopes)
    witness = decoded(columns, slopes, witness_t)
    assert witness == tuple(y - x for x, y in zip(units[0], units[1]))
    assert sum(x * x for x in witness) == 2
    jumps = union_event_count(tuple(map(abs, slopes)), left, right)
    assert jumps >= radix**n // 2 - 1
    return q, len(hull.basis), hull.fast_witnesses, hull.slow_events, hull.witness_probes, jumps, witness


if __name__ == "__main__":
    exhaustive, hierarchical, fast, slow = check_small()
    print(f"Small exhaustive comparisons: {exhaustive} passed")
    print(f"Signed hierarchical comparisons: {hierarchical} passed "
          f"({fast} fast witnesses, {slow} explicit slow events)")
    print("Mixed-sign seam: both strict cells decode to zero")
    q, rank, witnesses, slow, probes, total, word = check_ideal()
    print(f"Ideal control: n=8, a=3, radix=2^20, Q={q}, rank={rank}, index={q}")
    print(f"Distinct interior jumps: {total}")
    print(f"Integer hull: 2e0+(3I−J)Z^8; {len(witnesses)} fast witnesses "
          f"in {probes} probes, {slow} slow events")
    print("Coefficient cap 1: 17/17 strictly attained on the full period, 0/17 in this interval")
    print(f"Exact interval minimum 2, strict witness at 2/Q: {word}")
