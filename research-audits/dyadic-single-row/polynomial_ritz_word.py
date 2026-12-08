"""Deterministic odd-polynomial Ritz search from an integral Gram matrix.

Run `python3 polynomial_ritz_word.py` for a small self-check. SymPy is used
only for input matrices and the exact inverse Gram. The returned word is
scored exactly. The Ritz bound is an upper bound on its energy, not a
claim that it is shortest. See PHYSICAL_POLYNOMIAL_RITZ_SEARCH.md.
"""

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb, gcd, isqrt, lcm, prod
from operator import index

from sympy import Matrix


@lru_cache(maxsize=256)
def _power_sums(lo, hi, degree):
    """Unnormalized sums of every power through degree on [lo, hi]."""
    if lo == hi:
        return tuple(lo**j for j in range(degree + 1))
    sums = [hi - lo + 1]
    for j in range(1, degree + 1):
        lower_powers = sum(comb(j + 1, t) * sums[t] for t in range(j))
        sums.append(((hi + 1)**(j + 1) - lo**(j + 1) - lower_powers) // (j + 1))
    return tuple(sums)


def _positive_definite(rows):
    """Sylvester's criterion with fraction-free symmetric elimination."""
    a = [row[:] for row in rows]
    previous = 1
    for i, row in enumerate(a):
        pivot = row[i]
        if pivot <= 0:
            return False
        for j in range(i + 1, len(a)):
            for k in range(j, len(a)):
                a[j][k] = (pivot * a[j][k] - row[j] * row[k]) // previous
        previous = pivot
    return True


def _nonpositive_witness(rows):
    """Prefer a negative direction to a kernel vector when both exist."""
    a = [list(map(Fraction, row)) for row in rows]
    size = len(rows)
    eliminations = []
    kernel_index = None
    direction = [Fraction(0)] * size
    for i, row in enumerate(a):
        pivot = row[i]
        if pivot < 0:
            direction[i] = 1
            break
        if pivot == 0:
            partner = next((j for j in range(i + 1, size) if row[j]), None)
            if partner is not None:
                direction[partner] = 1
                direction[i] = -(a[partner][partner] + 1) / (2 * row[partner])
                break
            if kernel_index is None:
                kernel_index = i
            continue
        factors = [row[j] / pivot for j in range(i + 1, size)]
        eliminations.append((i, factors))
        for j, factor in enumerate(factors, start=i + 1):
            if factor:
                for k in range(j, size):
                    a[j][k] -= factor * row[k]
    else:
        if kernel_index is None:
            raise ArithmeticError("positive definite form has no nonpositive witness")
        direction[kernel_index] = 1

    for i, factors in reversed(eliminations):
        direction[i] = -sum(f * direction[j] for j, f in enumerate(factors, start=i + 1))
    denominator = lcm(*(v.denominator for v in direction))
    integers = [int(denominator * v) for v in direction]
    common = gcd(*integers)
    return tuple(v // common for v in integers)


def _monomials(grid_sizes, degree):
    active = [i for i, size in enumerate(grid_sizes) if size > 1]
    basis = []
    for total in range(1, min(degree, sum(grid_sizes) - len(grid_sizes)) + 1, 2):
        for sites in combinations_with_replacement(active, total):
            powers = [0] * len(grid_sizes)
            for i in sites:
                powers[i] += 1
            if all(powers[i] < grid_sizes[i] for i in sites):
                basis.append(tuple(powers))
    return basis


def _add_powers(a, b):
    return tuple(x + y for x, y in zip(a, b))


def _quadratic_terms(gram):
    terms = {}
    for i, row in enumerate(gram):
        for j in range(i, len(row)):
            if row[j]:
                powers = [0] * len(row)
                powers[i] += 1
                powers[j] += 1
                terms[tuple(powers)] = row[j] * (1 if i == j else 2)
    return terms


def _moment_matrices(basis, full, quadratic):
    @lru_cache(maxsize=None)
    def moment(powers):
        return prod(axis[j] for axis, j in zip(full, powers))

    @lru_cache(maxsize=None)
    def energy_moment(powers):
        return sum(c * moment(_add_powers(powers, t)) for t, c in quadratic.items())

    size = len(basis)
    mass = [[0] * size for _ in basis]
    energy = [[0] * size for _ in basis]
    for i, a in enumerate(basis):
        for j in range(i, size):
            powers = _add_powers(a, basis[j])
            mass[i][j] = mass[j][i] = moment(powers)
            energy[i][j] = energy[j][i] = energy_moment(powers)
    return mass, energy


def _pencil(energy, mass, threshold):
    return [[c - threshold * a for c, a in zip(crow, arow)]
            for crow, arow in zip(energy, mass)]


def _multiply(left, right):
    result = defaultdict(int)
    for a, u in left.items():
        for b, v in right.items():
            result[_add_powers(a, b)] += u * v
    return {powers: c for powers, c in result.items() if c}


def _integrate(poly, axis_moments):
    return sum(c * prod(m[j] for j, m in zip(powers, axis_moments))
               for powers, c in poly.items())


def _bisect_word(mass_poly, loss_poly, radii, max_power):
    moments = [_power_sums(-r, r, max_power) for r in radii]
    mass = _integrate(mass_poly, moments)
    loss = _integrate(loss_poly, moments)
    if mass <= 0 or loss > 0:
        raise ArithmeticError("invalid initial mass or conditional bound")
    strict = loss < 0
    word = []
    splits = 0
    for i, radius in enumerate(radii):
        lo, hi = -radius, radius
        while lo < hi:
            mid = (lo + hi) // 2
            moments[i] = _power_sums(lo, mid, max_power)
            left_mass = _integrate(mass_poly, moments)
            left_loss = _integrate(loss_poly, moments)
            keep_left = left_mass > 0 and (left_loss < 0 if loss < 0 else left_loss <= 0)
            if keep_left:
                hi = mid
                mass, loss = left_mass, left_loss
            else:
                lo = mid + 1
                mass -= left_mass
                loss -= left_loss
            splits += 1
        word.append(lo)
        moments[i] = _power_sums(lo, lo, max_power)
    if mass <= 0 or loss > 0 or (strict and loss == 0):
        raise ArithmeticError("binary extraction lost the witness")
    return tuple(word), strict, splits


def polynomial_ritz_word(gram, degree=1, incumbent=None, *, rectangular=False):
    """Return a nonzero integer word, its exact cost, and the Ritz bounds.

    `gram` is a positive definite integral matrix. `degree` is a positive
    integer. `incumbent` is any nonzero integer word in the written basis;
    by default the cheapest basis vector is used. Both the exact floor
    and ceiling of the least generalized eigenvalue are returned.

    With rectangular=True, each axis uses its own certified Cauchy bound.
    An axis with zero radius is pinned throughout the moment calculation.
    The default keeps the historical common radius.

    The algorithm uses only odd monomials and unnormalized integer sums.
    At each interval split the lower half is preferred if it preserves
    positive mass and the required strict or weak energy inequality.
    """
    matrix = Matrix(gram)
    dimension = matrix.rows
    if not dimension or matrix.cols != dimension or not matrix.is_symmetric():
        raise ValueError("gram must be nonempty, square and symmetric")
    if any(entry.is_Integer is not True for entry in matrix):
        raise ValueError("Gram entries must be integers")
    rows = [[int(entry) for entry in row] for row in matrix.tolist()]
    if not _positive_definite(rows):
        raise ValueError("gram must be positive definite")
    degree = index(degree)
    if degree < 1:
        raise ValueError("degree must be a positive integer")

    def cost(x):
        return sum(x[i] * rows[i][j] * x[j] for i in range(dimension)
                   for j in range(dimension))

    if incumbent is None:
        cheapest = min(range(dimension), key=lambda i: rows[i][i])
        incumbent = tuple(int(i == cheapest) for i in range(dimension))
    else:
        incumbent = tuple(index(x) for x in incumbent)
        if len(incumbent) != dimension or not any(incumbent):
            raise ValueError("incumbent must be a nonzero word of the Gram dimension")
    incumbent_energy = cost(incumbent)
    inverse = matrix.inv()
    bounds = [incumbent_energy * inverse[i, i] for i in range(dimension)]
    radii = tuple(isqrt(int(v.p) // int(v.q)) for v in bounds)
    radius = max(radii)
    if not rectangular:
        radii = (radius,) * dimension
    grid_sizes = tuple(2 * r + 1 for r in radii)
    basis = _monomials(grid_sizes, degree)
    max_power = 2 * min(degree, 2 * radius) + 2
    quadratic = _quadratic_terms(rows)
    full = [_power_sums(-r, r, max_power) for r in radii]
    mass, energy = _moment_matrices(basis, full, quadratic)

    lo, hi = 0, radius**2 * sum(abs(c) for c in quadratic.values())
    while lo < hi:
        mid = (lo + hi) // 2
        if _positive_definite(_pencil(energy, mass, mid)):
            lo = mid + 1
        else:
            hi = mid
    ceiling = lo
    coefficients = _nonpositive_witness(_pencil(energy, mass, ceiling))
    amplitude = {t: c for t, c in zip(basis, coefficients) if c}
    mass_poly = _multiply(amplitude, amplitude)
    deficit = dict(quadratic)
    deficit[(0,) * dimension] = -ceiling
    loss_poly = _multiply(deficit, mass_poly)
    raw, strict, splits = _bisect_word(mass_poly, loss_poly, radii, max_power)
    floor = ceiling - int(strict)
    raw_energy = cost(raw)
    if not any(raw) or raw_energy > floor:
        raise ArithmeticError("extracted word violates its certified energy bound")
    common = gcd(*raw)
    primitive = tuple(x // common for x in raw)
    primitive_energy = cost(primitive)
    word, best = (primitive, primitive_energy) if primitive_energy <= incumbent_energy else (
        incumbent, incumbent_energy)

    result = {
        "word": word, "energy": best,
        "raw_word": raw, "raw_energy": raw_energy,
        "primitive_word": primitive, "primitive_energy": primitive_energy,
        "incumbent": incumbent, "incumbent_energy": incumbent_energy,
        "ritz_floor": floor, "ritz_ceiling": ceiling, "amplitude": amplitude,
        "grid_radius": radius, "monomial_count": len(basis), "split_count": splits,
    }
    if rectangular:
        result["grid_radii"] = radii
    return result


if __name__ == "__main__":
    answer = polynomial_ritz_word([[2, -1], [-1, 2]], degree=3)
    assert answer["ritz_floor"] == answer["ritz_ceiling"] == answer["energy"] == 2
    for field in ("word", "energy", "ritz_floor", "ritz_ceiling", "monomial_count", "split_count"):
        print(f"{field} = {answer[field]}")
