"""Recover a hidden coefficient Gram and price a densely perturbed conductor graph.

The finite replay uses exact rational enumeration for the list and decomposition
calls. The solver receives only the scrambled Gram, scalar and residue map.
"""

from math import ceil, isqrt

from sympy import Matrix, Rational, diag, eye, zeros

from conductor_operator_lift import blocks, modulo_two, signed_shift
from invariant_gram_recovery import coefficient_axes, integral_multiple, nearby_forms
from ramified_conductor_distortion import least_through


def sparse_terms(dimension, cap):
    """List every integer word in the ball once by increasing occupied site."""
    def extend(start, weight, terms):
        yield weight, terms
        for magnitude in range(1, isqrt(cap - weight) + 1):
            next_weight = weight + magnitude**2
            for index in range(start, dimension):
                for signed in (-magnitude, magnitude):
                    yield from extend(index + 1, next_weight, (*terms, (index, signed)))

    yield from extend(0, 0, ())


def sparse_price(gram, scalar, residue, axes, cap):
    d = scalar.rows
    lift = (eye(d) - scalar).inv() * axes
    divisor, numerator = integral_multiple(lift)
    entries = [[int(x) for x in row] for row in numerator.tolist()]
    scale, energy = integral_multiple(lift.T * gram * lift)
    energy = [[int(x) for x in row] for row in energy.tolist()]
    masks = [sum((int(residue[i, j]) % 2) << i for i in range(d)) for j in range(d)]
    leaders = {}
    for weight, terms in sparse_terms(d, cap):
        physical = [sum(row[j] * s for j, s in terms) for row in entries]
        if any(x % divisor for x in physical):
            continue
        word = tuple(x // divisor for x in physical)
        mask = sum((x % 2) << j for j, x in enumerate(word))
        score = sum(s * t * energy[j][k] for j, s in terms for k, t in terms)
        key = (weight, mask)
        if key not in leaders or score < leaders[key][0]:
            leaders[key] = (score, 1, word)
        elif score == leaders[key][0]:
            _, count, example = leaders[key]
            leaders[key] = (score, count + 1, example)
    best, count, witness = None, 0, None
    for (weight, mask), (left, left_count, word) in leaders.items():
        dest = 0
        for j in range(d):
            if mask >> j & 1:
                dest ^= masks[j]
        for other in range(cap + 1 - weight):
            if weight + other == 0 or (other, dest) not in leaders:
                continue
            right, right_count, partner = leaders[other, dest]
            score = left + right
            if best is None or score < best:
                best, count, witness = score, 0, (word, partner)
            if score == best:
                count += left_count * right_count
    return (Rational(best, scale), count, witness) if best is not None else (None, 0, None)


def exact_minimum(gram, bound=None):
    scale, integral = integral_multiple(gram)
    cap = min(integral.diagonal()) if bound is None else int(bound * scale)
    minimum, count, _ = least_through(integral, cap)
    assert minimum is not None
    return Rational(minimum, scale), count


def binary_rank(a):
    pivots = {}
    for column in a.T.tolist():
        v = sum((int(x) % 2) << i for i, x in enumerate(column))
        while v and v.bit_length() in pivots:
            v ^= pivots[v.bit_length()]
        if v:
            pivots[v.bit_length()] = v
    return len(pivots)


def partial_prices(gram, residue, axes):
    """Price both intertrack kernel ideals using a partial semilinear map."""
    q = axes.T * gram * axes
    f = modulo_two(axes.inv() * residue * axes)
    m = q.rows // 2
    y = signed_shift(m)
    delta = eye(m) - y
    tau = diag(*[(-1)**j for j in range(m)])
    kappa = Rational(9, 8)
    prices, depths = [], []
    for i, j in ((0, 1), (1, 0)):
        a, b = slice(i*m, (i+1)*m), slice(j*m, (j+1)*m)
        assert binary_rank(f[b, a]) == m  # Same-track pairs have zero residue.
        depth = binary_rank(f[a, a])
        kernel = delta**depth
        assert modulo_two(f[a, a] * kernel).is_zero_matrix
        assert abs(kernel.det()) == 2**depth  # Exact index of the preimage.
        depths.append(depth)
        for power in range(2 * m):
            mate = delta.inv() * y**power * tau * delta
            if not modulo_two((mate - f[b, a]) * kernel).is_zero_matrix:
                continue
            assert abs(mate.det()) == 1 and all(x.is_Integer for x in mate)
            pullback = mate.T * q[b, b] * mate
            if not ((kappa * q[a, a] - pullback).is_positive_definite
                    and (kappa * pullback - q[a, a]).is_positive_definite):
                continue
            h = q[a, a] + pullback
            filtered, _ = exact_minimum(kernel.T * h * kernel)
            unfiltered, _ = exact_minimum(h)
            assert (kappa + 1) * filtered <= 4 * unfiltered
            prices.append(filtered)
            break
        else:
            raise AssertionError("No compatible near-isometry for this track")
    track_metric = diag(q[:m, :m], q[m:, m:])
    lower = Rational(15, 16)
    assert (q - lower * track_metric).is_positive_definite
    first = min(exact_minimum(q[:m, :m])[0], exact_minimum(q[m:, m:])[0])
    assert min(prices) < 3 * lower * first  # Three occupied tracks and pure pairs.
    return min(prices), depths


def recover(gram, scalar, residue):
    d = scalar.rows
    delta = eye(d) - scalar
    h = delta.inv().T * gram * delta.inv()
    assert scalar.T * gram * scalar == gram
    assert modulo_two(residue**2 - scalar.inv()).is_zero_matrix
    ratio = Rational(165, 124)
    for candidate, distance in nearby_forms(h, scalar, d // 2, ratio):
        axes = coefficient_axes(candidate, scalar, d // 2)
        if axes is None:
            continue
        reference = delta.T * candidate * delta
        for cap in range(4, ceil(8 * ratio) + 1):
            answer, count, witness = sparse_price(gram, scalar, residue, axes, cap)
            if answer is not None and ((cap + 1)*gram - answer*reference).is_positive_definite:
                left, right = map(Matrix, witness)
                assert modulo_two(right - residue*left).is_zero_matrix
                assert (left.T*gram*left + right.T*gram*right)[0] == answer
                return answer, count, witness, cap, axes, candidate, distance
    raise AssertionError("No recovered form passed the original-energy certificate")


def replay(m, h=None):
    y, one = signed_shift(m), eye(m)
    scalar = diag(y, y)
    delta, plus = one - y, one + y
    derivatives = diag(delta, plus)
    base = derivatives.T * derivatives + eye(2*m) / m**2
    dense = sum(((j + 1) * y**j for j in range(m)), zeros(m))
    noise_shape = blocks(zeros(m), dense, dense.T, one)
    noise = derivatives.T * noise_shape * derivatives / (128 * (1 + m*(m+1)//2))
    perturbed = base + noise
    assert (base / 32 + noise).is_positive_definite and (base / 32 - noise).is_positive_definite
    assert all(perturbed[i, m+j] for i in range(m) for j in range(m))
    assert perturbed[:m, :m].det() != perturbed[m:, m:].det()

    shear = one if h is None else modulo_two((one + y)**(m-h+1))
    residue = blocks(shear, y.inv() + shear**2, one, shear)
    chart = blocks(one, one + y, zeros(m), one) * blocks(one, zeros(m), y, one)
    # This extra integral column operation even scrambles the scalar action.
    extra = eye(2*m)
    extra[m-1, 0] = 1
    chart *= extra
    assert abs(chart.det()) == 1
    given = chart.T * perturbed * chart
    action = chart.inv() * scalar * chart
    f = modulo_two(chart.inv() * residue * chart)
    answer, count, _, cap, axes, recovered, distance = recover(given, action, f)
    unit = plus * delta.inv()
    hidden = chart.T * diag(one, unit.T * unit) * chart
    assert recovered == hidden
    if h is None:
        assert sparse_price(given, action, f, axes, 4)[0] is None and cap == 6
        graph = "unit_shear"
    else:
        partial, depths = partial_prices(given, f, axes)
        assert partial == answer and cap == 4 and depths == [h-1, h-1]
        graph = f"h={h} partial_depths={depths}"
    original = blocks(eye(2*m), zeros(2*m), f, 2 * eye(2*m))
    parent = original.T * diag(given, given) * original
    assert exact_minimum(parent, answer) == (answer, count)
    print(f"m={m} {graph} dense_entries={m*m} bilinear_rank={4*m} "
          f"gram_squared_distance={float(distance):.6f} cap={cap} "
          f"minimum={answer} minimizers={count} full_parent_confirmed=True")


if __name__ == "__main__":
    replay(4, 2)
    replay(8, 4)
    replay(4)
