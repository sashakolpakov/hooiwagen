"""Exact construction and finite checks for the conductor-symmetry reduction."""

from itertools import product
from math import isqrt

from sympy import Matrix, Rational, ceiling, diag, eye, zeros


def invariant_forms(rotation, swap, degree):
    dimension = rotation.rows
    powers = []
    power = rotation
    for _ in range(degree.bit_length() - 1):
        powers.append(power)
        power = power**2
    positions = [(i, j) for i in range(dimension) for j in range(i, dimension)]
    forms = []
    columns = []
    for i, j in positions:
        form = zeros(dimension)
        form[i, j] = form[j, i] = 1
        form += swap.T * form * swap
        for power in powers:
            form += power.T * form * power
        if form != zeros(dimension):
            forms.append(form)
            columns.append(Matrix([form[a, b] for a, b in positions]))
    pivots = Matrix.hstack(*columns).rref()[1]
    return [forms[i] for i in pivots]


def symmetric_double(gram, scalar, degree, epsilon=Rational(1, 8)):
    """Return the integral Gram, scalar, conductor involution and encoding data."""
    size = gram.rows
    if degree < 4 or degree & (degree - 1) or not 0 < epsilon < 1:
        raise ValueError("expected a dyadic degree >= 4 and 0 < epsilon < 1")
    if scalar**degree != -eye(size) or scalar.T * gram * scalar != gram:
        raise ValueError("incompatible scalar action")
    if gram.is_positive_definite is not True or gram != gram.T:
        raise ValueError("expected a symmetric positive definite Gram matrix")
    if any(value.is_Integer is not True for value in (*gram, *scalar)):
        raise ValueError("expected integral matrices in a lattice basis")

    baseline = diag(gram, gram)
    rotation = diag(scalar, -scalar)
    swap = zeros(2 * size)
    swap[:size, size:] = swap[size:, :size] = eye(size)
    forms = invariant_forms(rotation, swap, degree)
    largest_entry = max(abs(value) for form in forms for value in form)
    bound = max(1, ceiling(baseline.rows * largest_entry * baseline.inv().trace()))
    incumbent = max(gram.diagonal())
    radix = 2 + max(8 * bound * (incumbent + 1), ceiling(8 * bound / epsilon))
    encoded = baseline
    for form in forms:
        encoded = radix * encoded + form
    return encoded, rotation, swap, forms, radix, bound


def signed_shift(degree):
    rotation = zeros(degree)
    for j in range(degree - 1):
        rotation[j + 1, j] = 1
    rotation[0, -1] = -1
    return rotation


def ball(dimension, squared_radius):
    if dimension == 0:
        yield ()
        return
    limit = isqrt(squared_radius)
    for coordinate in range(-limit, limit + 1):
        for rest in ball(dimension - 1, squared_radius - coordinate**2):
            yield (coordinate, *rest)


def energy(gram, vector):
    return (vector.T * gram * vector)[0]


def prime_ideal():
    # The residue of X at 2 in F_17 has order eight.
    degree = 4
    basis = eye(degree)
    basis[0, 0] = 17
    for j in range(1, degree):
        basis[0, j] = -(2**j)
    inverse = basis.inv()
    gram = basis.T * basis
    scalar = inverse * signed_shift(degree) * basis
    # 2-X is a witness of energy 5. Enumerate the physical ball exactly.
    vectors = []
    for word in ball(degree, 5):
        if sum(a * 2**j for j, a in enumerate(word)) % 17 == 0:
            vectors.append(inverse * Matrix(word))
    return degree, gram, scalar, 5, vectors


def rank_two():
    degree = 4
    identity = eye(degree)
    gram = Matrix.vstack(
        Matrix.hstack(3 * identity, identity),
        Matrix.hstack(identity, 4 * identity),
    )
    scalar = diag(signed_shift(degree), signed_shift(degree))
    # G >= 2I by completing a square, and a first-row unit has energy 3.
    vectors = [Matrix(word) for word in ball(2 * degree, 1)]
    return degree, gram, scalar, 3, vectors


def replay(name, fixture):
    degree, gram, scalar, cap, vectors = fixture()
    delta = Rational(1, 4 * (max(gram.diagonal()) + 1))
    epsilon = delta / 4
    encoded, rotation, swap, forms, radix, bound = symmetric_double(
        gram, scalar, degree, epsilon
    )
    rank = gram.rows // degree
    assert len(forms) == rank**2 * degree
    assert rotation.T * encoded * rotation == encoded
    assert swap.T * encoded * swap == encoded and swap * rotation == -rotation * swap

    # Generate the rational algebra until its dimension stabilizes.
    inverse = diag(gram, gram).inv()
    operators = [inverse * form for form in forms]
    basis = [eye(encoded.rows)]
    while True:
        candidates = basis + [a * b for a, b in product(basis, operators)]
        columns = [matrix.reshape(encoded.rows**2, 1) for matrix in candidates]
        pivots = Matrix.hstack(*columns).rref()[1]
        if len(pivots) == len(basis):
            break
        basis = [candidates[i] for i in pivots]
    assert len(basis) == 2 * rank**2 * degree

    distortion = Rational(bound, radix - 1)
    assert (1 - distortion) * (cap + 1) > (1 + distortion) * cap
    words = [(w, energy(gram, w)) for w in vectors]
    words = [(w, q) for w, q in words if q <= cap]
    original = min(q for _, q in words if q)
    parent = []
    for (left, left_q), (right, right_q) in product(words, repeat=2):
        if 0 < left_q + right_q <= cap:
            value = energy(encoded, left.col_join(right))
            parent.append((value, left_q, right_q))
    minimum = min(value for value, _, _ in parent)
    winners = [(a, b) for value, a, b in parent if value == minimum]
    assert all(sorted(pair) == [0, original] for pair in winners)
    for sign in (1, -1):
        child = min(energy(encoded, w.col_join(sign * w)) for w, q in words if q)
        assert (2 - epsilon) * minimum < child < 2 * minimum

    # Complete the near-minimum residue match in the positive fixed child.
    # The cutoff inequality excludes every original word outside our ball.
    assert (1 + delta) * (1 + distortion) * cap < (1 - distortion) * (cap + 1)
    fixed_words = [w.col_join(w) for w, q in words if q]
    fixed = [(a, energy(encoded, a)) for a in fixed_words]
    child_minimum = min(q for _, q in fixed)
    near = [(a, q) for a, q in fixed if q <= (1 + delta) * child_minimum]
    matches = 0
    for (a, qa), (b, qb) in product(near, repeat=2):
        w = (a + rotation * b) / 2
        if all(entry.is_Integer for entry in w):
            assert qa + qb == 4 * energy(encoded, w)
            assert energy(diag(gram, gram), w) == original
            assert max(qa, qb) > child_minimum
            matches += 1
    assert matches > 0
    print(
        f"{name}: ring rank {rank}, degree {degree}, original squared minimum {original}, "
        f"{len(winners)} parent minima, both fixed-child ratios in (15/8, 2), "
        f"{matches} compatible near-minimum pairs, {len(forms)} invariant forms, "
        f"{int(max(abs(x) for x in encoded)).bit_length()} Gram bits"
    )


if __name__ == "__main__":
    replay("prime ideal", prime_ideal)
    replay("free module", rank_two)
