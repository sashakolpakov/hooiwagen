"""Exact rank-two conductor examples. Run with python3 experiments/conductor_symmetry_examples.py."""

from itertools import combinations, product

from sympy import GF, Matrix, diag, eye, zeros


def orbit_action(n):
    """Columns are the images of the coefficient basis under multiplication by X."""
    action = zeros(n)
    for j in range(n - 1):
        action[j + 1, j] = 1
    action[0, n - 1] = -1
    return action


def semilinear_columns(n, swap, exponents):
    """Signed basis images forced by S(Xv) = -X S(v) and the two generator images."""
    columns = []
    for block, exponent in enumerate(exponents):
        target_block = 1 - block if swap else block
        for j in range(n):
            turns, index = divmod(exponent + j, n)
            sign = (-1) ** ((turns + j) % 2)
            columns.append((target_block * n + index, sign))
    return columns


def semilinear_isometries(n, gram):
    # The proved lower bound on the sharp form restricts every minimum to an axis.
    # The two full signed orbits must be permuted by any invertible semilinear map.
    entries = gram.tolist()
    isometries = []
    involutions = []
    for swap, first, second in product((False, True), range(2 * n), range(2 * n)):
        columns = semilinear_columns(n, swap, (first, second))
        preserves = all(
            s * t * entries[u][v] == entries[i][j]
            for i, (u, s) in enumerate(columns)
            for j, (v, t) in enumerate(columns)
        )
        if preserves:
            key = (swap, first, second)
            isometries.append(key)
            if all(columns[j] == (i, sign) for i, (j, sign) in enumerate(columns)):
                involutions.append(key)
    assert isometries == [(True, k, k) for k in range(2 * n)]
    assert involutions == [(True, 0, 0), (True, n, n)]
    return len(isometries), len(involutions)


def connected_axis_graph(gram):
    reached = {0}
    frontier = [0]
    while frontier:
        i = frontier.pop()
        for j in range(gram.rows):
            if j not in reached and gram[i, j]:
                reached.add(j)
                frontier.append(j)
    return len(reached) == gram.rows


def small_ball_minima(gram, radius_squared):
    """Enumerate the nonzero coefficient ball of squared radius one or two."""
    assert radius_squared in (1, 2)
    best = None
    minima = []
    for support_size in range(1, radius_squared + 1):
        for sites in combinations(range(gram.rows), support_size):
            for signs in product((-1, 1), repeat=support_size):
                energy = sum(
                    s * t * gram[i, j]
                    for i, s in zip(sites, signs)
                    for j, t in zip(sites, signs)
                )
                if best is None or energy < best:
                    best, minima = energy, []
                if energy == best:
                    minima.append(tuple(zip(sites, signs)))
    return best, minima


def check_matching_maps(n):
    # Reduce the lower signed shift modulo two on both lanes.
    lower = orbit_action(n // 2).to_DM(domain=GF(2))
    unit = lower**0
    inverse = lower ** (n // 2 - 1)
    zero = unit - unit
    s = unit + lower + lower**2
    first = zero.hstack(inverse).vstack(unit.hstack(zero))
    change = unit.hstack(s).vstack(zero.hstack(unit))
    second = change * first * change
    eta = lower.hstack(zero).vstack(zero.hstack(lower))
    assert change**2 == eta**0 and eta * second**2 == eta**0
    assert first.to_Matrix()[:, 0] == eye(n)[:, n // 2]
    for action in (second, eta * second):
        binary = action.to_Matrix()
        assert all(sum(binary[:, j]) >= 3 for j in range(n))
    # A mixed pair of total energy <= 3 must have a unit on one side.
    # The column check excludes every such pair for the conjugate map.


def check_degree(n):
    rotation = orbit_action(n)
    sigma = diag(*[(-1) ** j for j in range(n)])
    action = diag(rotation, rotation)
    twist = zeros(2 * n)
    twist[:n, n:] = sigma
    twist[n:, :n] = sigma
    plus = Matrix.vstack(eye(n), sigma)
    minus = Matrix.vstack(eye(n), -sigma)
    assert twist**2 == eye(2 * n) and twist * action == -action * twist
    assert twist * plus == plus and twist * minus == -minus

    # The graph of sigma gives the entire integral fixed child, since the
    # first n entries of a fixed vector are its free integral coordinates.
    # Together with its rotated copy it measures all gluing classes.
    glue_index = abs(Matrix.hstack(plus, action * plus).det())
    assert glue_index == 2**n
    defect_numerator = (eye(2 * n) - action ** (n // 2)) * (eye(2 * n) + twist)
    defect_bits = defect_numerator.to_DM(domain=GF(2)).rank()
    assert defect_bits == n // 2
    # On the full glue quotient the doubled fixed projection is x+sigma(y)
    # modulo two, so its cyclic action is rotation reduced modulo two.
    nilpotent = (eye(n) + rotation).to_DM(domain=GF(2))
    assert not (nilpotent ** (n - 1)).is_zero_matrix
    assert (nilpotent**n).is_zero_matrix

    scale = 5
    even = rotation + rotation.T
    odd = rotation - rotation.T
    error = Matrix.vstack(Matrix.hstack(even, odd), Matrix.hstack(-odd, -even))
    sharp = scale * eye(2 * n) + error
    assert error.T == error and error**2 == 4 * eye(2 * n)
    assert action.T * sharp * action == sharp and twist.T * sharp * twist == sharp
    assert connected_axis_graph(sharp)
    # E²=4I certifies q >= (scale-2)||x||² on all integer vectors.
    sharp_min, axes = small_ball_minima(sharp, scale // (scale - 2))
    assert sharp_min == scale and len(axes) == 4 * n
    for child in (plus, minus):
        assert child.T * child == 2 * eye(n)
        child_min, child_axes = small_ball_minima(
            child.T * sharp * child, (2 * scale) // (2 * (scale - 2))
        )
        assert child_min == 2 * scale and len(child_axes) == 2 * n
    exchange = zeros(n)
    for j in range(0, n, 2):
        exchange[j, j + 1] = exchange[j + 1, j] = 1
    assert plus.T * sharp * plus == 10 * eye(n) + 4 * exchange
    # Starting with a single child minimum, join its isometry orbit.
    orbit = []
    for base in (eye(n)[:, 0], exchange[:, 0]):
        for k in range(n):
            orbit.append(plus * rotation ** (2 * k) * base)
    assert len({tuple(vector) for vector in orbit}) == 2 * n
    matched = set()
    for a, b in product(orbit, repeat=2):
        vector = (a + action * b) / 2
        if all(coordinate.is_Integer for coordinate in vector):
            assert (vector.T * sharp * vector)[0] == scale
            matched.add(tuple(vector))
    assert len(matched) == 4 * n
    isometries, involutions = semilinear_isometries(n, sharp)

    # q(x,y)=||x+y||²+scale||x-y||² >= 2||(x,y)||².
    plus_row = Matrix.hstack(eye(n), eye(n))
    minus_row = Matrix.hstack(eye(n), -eye(n))
    fallback = plus_row.T * plus_row + scale * minus_row.T * minus_row
    assert plus_row.T * plus_row + minus_row.T * minus_row == 2 * eye(2 * n)
    assert action.T * fallback * action == fallback
    assert twist.T * fallback * twist == fallback
    fallback_min, pairs = small_ball_minima(fallback, 4 // 2)
    assert fallback_min == 4
    assert set(pairs) == {
        ((j, s), (n + j, s)) for j in range(n) for s in (-1, 1)
    }
    child_gram = plus.T * fallback * plus
    assert child_gram == diag(*[4 if j % 2 == 0 else 4 * scale for j in range(n)])
    child_min = min(child_gram.diagonal())
    determinant = child_gram.det()
    cutoff = (2 * (child_min - 1))**n
    assert child_min == fallback_min and determinant == (16 * scale) ** (n // 2)
    assert determinant > cutoff
    if n >= 8:
        check_matching_maps(n)
    print(
        f"n={n} glue={glue_index} defect_index={2**defect_bits} "
        f"sharp_min={sharp_min} fixed_min={2 * sharp_min} "
        f"candidates={2 * (2 * n)**2} semilinear={isometries} involutions={involutions} "
        f"matched_parent_minima={len(matched)} fallback_min={fallback_min} "
        f"fixed_det={determinant} cutoff={cutoff}"
    )


if __name__ == "__main__":
    for degree in (4, 8, 16):
        check_degree(degree)
