"""List nearby integral unimodular invariant forms on small exact examples.

The finite decoder enumerates rational ellipsoids. The complexity proof uses
the published module-lattice list decoder on the same lattice of forms.
"""

from math import lcm

from flint import fmpz_mat
from sympy import (
    Matrix, Poly, Rational, diag, eye, integer_nthroot, intervals, kronecker_product, zeros,
)
from sympy.matrices.normalforms import hermite_normal_form

from blind_small_glue_frames import sphere
from conductor_operator_lift import signed_shift


def integral_multiple(matrix):
    denominator = lcm(*(int(x.q) for x in matrix))
    return denominator, (denominator * matrix).applyfunc(int)


def flint_matrix(matrix):
    return fmpz_mat([[int(x) for x in row] for row in matrix.tolist()])


def reduced_coordinates(gram):
    _, integral = integral_multiple(gram)
    original = flint_matrix(integral)
    reduced, change = original.lll(transform=True, rep="gram", gram="exact")
    assert abs(change.det()) == 1 and reduced == change * original * change.transpose()
    return Matrix(change.tolist()).T


def approximate_root(value, degree):
    """A dyadic lower approximation to a positive rational's degree-th root."""
    exponent = (int(value.p).bit_length() - int(value.q).bit_length()) // degree - 9
    unit = Rational(2) ** exponent
    integer, _ = integer_nthroot(int(value / unit**degree), degree)
    result = integer * unit
    assert result**degree <= value < (Rational(129, 128) * result)**degree
    return result


def invariant_forms(scalar):
    """A saturated integer basis of all bilinear forms fixed by the scalar."""
    dimension = scalar.rows
    equation = kronecker_product(scalar.T, scalar.T) - eye(dimension**2)
    hnf, transform = flint_matrix(equation.T).hnf(transform=True)
    rows = [row for row, image in zip(transform.tolist(), hnf.tolist()) if not any(image)]
    vectors = Matrix(rows).T
    assert equation * vectors == zeros(dimension**2, len(rows))
    return vectors


def scale_balls(rank, max_ratio):
    """Cover the possible scale of the hidden form, starting at the determinant scale."""
    if max_ratio < 1 or rank * (max_ratio - 1)**2 >= 4:
        raise ValueError("The requested ratio is outside the proved range")
    mesh = Rational(1, 8)
    while rank * (1 + mesh)**2 * (max_ratio - 1 + mesh*(max_ratio + 1))**2 >= 4:
        mesh /= 2
    relative_radius = (max_ratio - 1) / (max_ratio + 1) + mesh
    upper = lower = Rational(1)
    yield upper, rank * relative_radius**2
    while upper < max_ratio or lower * max_ratio * Rational(129, 128) > 1:
        if upper < max_ratio:
            upper *= 1 + mesh
            yield upper, rank * (upper * relative_radius)**2
        if lower * max_ratio * Rational(129, 128) > 1:
            lower /= 1 + mesh
            yield lower, rank * (lower * relative_radius)**2


def ratio_at_most(known, candidate, max_ratio):
    """Exactly compare the largest eigenvalue to max_ratio times the smallest."""
    spectrum = (candidate.inv() * known).charpoly().as_poly().sqf_part()
    variable = spectrum.gen
    scaled = spectrum.compose(Poly(variable / max_ratio, variable))
    roots = intervals([spectrum, scaled])
    largest = max(i for i, (_, polynomials) in enumerate(roots) if 0 in polynomials)
    smallest_scaled = min(i for i, (_, polynomials) in enumerate(roots) if 1 in polynomials)
    return largest <= smallest_scaled


def nearby_forms(known, scalar, degree, max_ratio):
    """Yield invariant positive unimodular forms within the specified condition ratio."""
    dimension = known.rows
    rank, remainder = divmod(dimension, degree)
    assert not remainder and scalar**degree == -eye(dimension)
    assert scalar.T * known * scalar == known
    normalized = known / approximate_root(known.det(), dimension)
    vectors = invariant_forms(scalar)
    assert vectors.cols == rank**2 * degree
    inverse = normalized.inv()
    weighted = Matrix.hstack(*[
        (inverse * vectors[:, j].reshape(dimension, dimension) * inverse).reshape(dimension**2, 1)
        for j in range(vectors.cols)
    ])
    gram = weighted.T * vectors / degree
    change = reduced_coordinates(gram)
    vectors = vectors * change
    gram = change.T * gram * change
    pivots = list(vectors.T.rref()[1])
    target = normalized.reshape(dimension**2, 1)
    center = vectors[pivots, :].inv() * target[pivots, :]
    assert vectors * center == target
    seen = set()
    for scale, radius_squared in scale_balls(rank, Rational(max_ratio)):
        for squared, word in sphere(gram, -scale*center, radius_squared, {"points": 0}):
            if word in seen:
                continue
            seen.add(word)
            candidate = (vectors * Matrix(word)).reshape(dimension, dimension)
            if (candidate == candidate.T and candidate.det() == 1 and candidate.is_positive_definite
                    and ratio_at_most(normalized, candidate, max_ratio)):
                yield candidate, squared


def coefficient_axes(gram, scalar, degree):
    dimension = scalar.rows
    change = reduced_coordinates(gram)
    units = set()
    for cost, word in sphere(change.T * gram * change, [0] * dimension, 1, {"points": 0}):
        if cost == 1:
            units.add(tuple(change * Matrix(word)))
    if len(units) != 2 * dimension:
        return None
    columns = []
    while units:
        vector = Matrix(min(units))
        for _ in range(degree):
            if tuple(vector) not in units:
                return None
            columns.append(vector)
            units.remove(tuple(vector))
            units.remove(tuple(-vector))
            vector = scalar * vector
    axes = Matrix.hstack(*columns)
    return axes if axes.T * gram * axes == eye(dimension) and abs(axes.det()) == 1 else None


def even_unimodular_replay():
    # D8 and (1/2,...,1/2) generate E8 in ordinary Euclidean coordinates.
    dimension = 8
    one = eye(dimension)
    differences = [one[:, i] - one[:, i+1] for i in range(dimension-1)]
    even_sum = Matrix.hstack(*differences, one[:, -2] + one[:, -1])
    basis = hermite_normal_form((2*even_sum).row_join(Matrix.ones(dimension, 1))) / 2
    shear = eye(dimension)
    shear[0, 3], shear[6, 2] = 5, -3
    basis *= shear
    hidden = basis.T * basis
    assert hidden.det() == 1 and all(x.is_Integer for x in hidden)
    assert all(x % 2 == 0 for x in hidden.diagonal())

    complex_structure = diag(*[signed_shift(2) for _ in range(4)])
    scalar = basis.inv() * complex_structure * basis
    assert all(x.is_Integer for x in scalar)
    weights = [Rational(1), Rational(11, 10), Rational(6, 5), Rational(7, 5)]
    physical = diag(*(weight for weight in weights for _ in range(2)))
    multiple = Rational(2**35, 113)
    known = multiple * basis.T * physical * basis
    forms = list(nearby_forms(known, scalar, 2, Rational(7, 5)))
    assert any(candidate == hidden for candidate, _ in forms)
    assert not ratio_at_most(known, hidden, Rational(139, 100))
    # Independent finite control on the original metric. Hidden-energy four
    # already exceeds the price of an exhibited hidden-energy-two vector.
    change = reduced_coordinates(hidden)
    roots = [change * Matrix(word) for cost, word in
             sphere(change.T * hidden * change, [0]*dimension, 2, {"points": 0}) if cost]
    best = min((v.T * known * v)[0] for v in roots)
    assert (known - multiple*hidden).is_positive_semidefinite and best < 4*multiple
    assert len(roots) == 240
    direct = min(cost for cost, _ in sphere(change.T * known * change, [0]*dimension,
                                            best, {"points": 0}) if cost)
    assert direct == best
    print(f"degree=2 ring_rank=4 bilinear_rank=32 candidates={len(forms)} "
          f"even_unimodular=True roots={len(roots)} exact_min_over_scale={best/multiple}")


if __name__ == "__main__":
    even_unimodular_replay()
