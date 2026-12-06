"""Recover a conductor square root from its residue and a rational metric.

The small instances use exact ellipsoid enumeration for the low subspace
and the quotient list. The asymptotic theorem uses the published filtration
and list-decoding algorithms for those two steps.
"""

from sympy import Matrix, Rational, diag, eye, zeros

from blind_small_glue_frames import sphere


def blocks(a, b, c, d):
    return a.row_join(b).col_join(c.row_join(d))


def linear_combination(basis, word):
    return sum((k * matrix for k, matrix in zip(word, basis) if k),
               zeros(*basis[0].shape))


def ball(gram, cap, shift=None):
    if shift is None:
        shift = [0] * gram.rows
    return sphere(gram, shift, cap, {"points": 0})


def modulo_two(matrix):
    return matrix.applyfunc(lambda x: x % 2)


def signed_shift(degree):
    eta = zeros(degree)
    for j in range(degree-1):
        eta[j+1, j] = 1
    eta[0, degree-1] = -1
    return eta


def trace_free_basis(eta):
    m = eta.rows
    zero = zeros(m)
    powers = [eta**j for j in range(m)]
    return ([blocks(x, zero, zero, -x) for x in powers]
            + [blocks(zero, x, zero, zero) for x in powers]
            + [blocks(zero, zero, x, zero) for x in powers])


def recover(gram, eta, residue):
    """Input-only recovery on fixtures whose short nilpotent projects onto b."""
    m = eta.rows
    scalar = diag(eta, eta)
    square = scalar.inv()
    basis = trace_free_basis(eta)
    inverse_gram = gram.inv()
    adjoints = [inverse_gram * x.T * gram for x in basis]
    metric = Matrix(3*m, 3*m,
                    lambda i, j: (adjoints[i] * basis[j]).trace() / m)

    low_words = [Matrix(z) for length, z in ball(metric, Rational(1, 2)) if length]
    assert len(low_words) == 2*m
    # Rotations of one of these vectors must span the entire low part.
    nilpotent = linear_combination(basis, low_words[0])
    assert nilpotent * nilpotent == zeros(2*m)
    low_operators = [scalar**j * nilpotent for j in range(m)]
    basis_columns = Matrix.hstack(*(x.reshape(4*m*m, 1) for x in basis))
    low_columns = Matrix.hstack(*(x.reshape(4*m*m, 1) for x in low_operators))
    low, _ = basis_columns.gauss_jordan_solve(low_columns)
    assert low.row_join(Matrix.hstack(*low_words)).rank() == low.rank() == m
    axes = eye(3*m)
    coordinates = Matrix.hstack(low, axes[:, :m], axes[:, 2*m:])
    assert abs(coordinates.det()) == 1

    # In the scalar power basis each entry is read from its first column.
    supplied = Matrix.vstack(residue[:m, 0], residue[:m, m], residue[m:, 0])
    assert modulo_two(linear_combination(basis, supplied)) == residue
    base = modulo_two(coordinates.inv() * supplied)
    transformed = coordinates.T * metric * coordinates
    lower = transformed[:m, :m]
    cross = transformed[:m, m:]
    quotient = transformed[m:, m:] - cross.T * lower.inv() * cross
    offset = base[m:, :] / 2

    projected = 0
    roots = []
    for _, word in ball(4 * quotient, Rational(10, 3), offset):
        projected += 1
        high = 2 * (Matrix(word) + offset)
        representative = coordinates * Matrix.vstack(base[:m, :], high)
        a = linear_combination(basis, representative)
        changes = [a*x + x*a for x in low_operators]
        equations = Matrix.hstack(*(x.reshape(4*m*m, 1) for x in changes))
        try:
            correction, parameters = equations.gauss_jordan_solve(
                (square - a*a).reshape(4*m*m, 1))
        except ValueError:
            continue
        assert parameters.rows == 0
        if any(not t.is_Integer or t % 2 for t in correction):
            continue
        lift = a + linear_combination(low_operators, correction)
        assert lift*lift == square and modulo_two(lift) == residue
        energy = (inverse_gram * lift.T * gram * lift).trace() / m
        if energy <= Rational(10, 3) and (3*gram - lift.T*gram*lift).is_positive_semidefinite:
            roots.append(lift)
    return roots, projected


def replay(m, track_weight):
    eta = signed_shift(m)
    zero, one = zeros(m), eye(m)
    chart = blocks(one, zero, one + eta, one)
    gram = chart.T * diag(one, track_weight * one) * chart
    planted = chart.inv() * blocks(zero, eta.inv(), one, zero) * chart
    residue = modulo_two(planted)
    roots, projected = recover(gram, eta, residue)
    assert len(roots) == 2 and planted in roots and -planted in roots
    lift = roots[0]
    energy = (gram.inv() * lift.T * gram * lift).trace() / m
    assert energy == track_weight + Rational(1, track_weight)

    # Check the lower-degree Gram and the original graph in separate searches.
    # At weight three pure and mixed minima may tie.
    cap = track_weight + 1
    child_gram = gram + lift.T * gram * lift
    child_min = min(cost for cost, _ in ball(child_gram, cap) if cost)
    words = [(cost, Matrix(z)) for cost, z in ball(gram, cap)]
    parent_min = min(q + r for q, x in words for r, y in words
                     if 0 < q+r <= cap and modulo_two(y-residue*x).is_zero_matrix)
    assert child_min == parent_min == cap
    print(f"m={m} squared_distortion={track_weight} projected={projected} "
          f"lifts={len(roots)} frobenius_squared={energy} "
          f"child_answer={child_min} graph_min={parent_min}")


def rank_one_replay(n, diagonal=5, max_distortion=3):
    scalar = signed_shift(n)
    identity = eye(n)
    sign_change = diag(*[(-1)**j for j in range(n)])
    gram = diagonal*identity + scalar + scalar.T
    basis = [scalar**j * sign_change for j in range(n)]
    inverse_gram = gram.inv()
    adjoints = [inverse_gram * x.T * gram for x in basis]
    metric = Matrix(n, n, lambda i, j: (adjoints[i] * basis[j]).trace() / n)
    assert metric.det() == 1
    # The semilinear part is the identity modulo 2 on the free ideal.
    # The multiplier has one of two residues from the two ideal charts.
    residues = [identity[:, 0], Matrix([0] + [1] * (n-1))]
    cap = (max_distortion + Rational(1, max_distortion)) / 2
    roots = []
    for residue in residues:
        for _, word in ball(4*metric, cap, residue/2):
            lift = linear_combination(basis, 2*Matrix(word) + residue)
            distortion_test = max_distortion*gram - lift.T*gram*lift
            if lift**2 == identity and distortion_test.is_positive_semidefinite:
                roots.append(lift)
    assert sign_change in roots and -sign_change in roots
    assert sign_change.T * gram * sign_change != gram
    fixed = identity[:, ::2]
    assert abs(fixed.row_join(scalar * fixed).det()) == 1
    child_min = min(q for q, _ in ball(fixed.T * gram * fixed, diagonal) if q)
    parent_min = min(q for q, _ in ball(gram, diagonal) if q)
    assert parent_min == child_min == diagonal
    if max_distortion > 3:
        assert (3*gram-sign_change.T*gram*sign_change).is_positive_semidefinite is False
        assert (max_distortion*gram - sign_change.T*gram*sign_change).is_positive_definite
    print(f"rank_one_degree={n} distortion_cap={max_distortion} involutions={len(roots)} "
          f"fixed_min={child_min} parent_min={parent_min}")


if __name__ == "__main__":
    for degree in (2, 4):
        for weight in (2, 3):
            replay(degree, weight)
    for degree in (4, 8):
        rank_one_replay(degree)
    rank_one_replay(8, diagonal=3, max_distortion=5)
