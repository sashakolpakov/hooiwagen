"""Check a nonzero affine hyperplane on a rank-three Gaussian prime dual.

Run with python3 -B and python-flint. All coordinates below are scaled by p.
The projected lattice supplies the four trial values. A separate enumeration
of the original six-dimensional lattice checks the result.
"""

from fractions import Fraction
from math import isqrt

from flint import fmpz, fmpz_mat

from check_smaller_prime_metric_recovery import (
    add_multiple, axes, dot, exact_first_shell, gram_schmidt, lll_rows, residue_kernel,
)


def times_i(word):
    result = []
    for real, imag in zip(word[::2], word[1::2], strict=True):
        result.extend((-imag, real))
    return result


def affine_prefix(rows, anchor, squared_cap):
    orthogonal, squared_lengths, _ = gram_schmidt(rows)
    stop = max((j + 1 for j, length in enumerate(squared_lengths)
                if length <= 4 * squared_cap), default=0)
    residual = list(anchor)
    spent = Fraction(0)
    for j in reversed(range(stop, len(rows))):
        level = dot(residual, orthogonal[j]) / squared_lengths[j]
        nearest = round(level)
        spent += (level - nearest)**2 * squared_lengths[j]
        if spent > squared_cap:
            return None
        residual = add_multiple(residual, rows[j], -nearest)
    return residual, rows[:stop]


def combination(coefficients, rows):
    return [sum(c * row[j] for c, row in zip(coefficients, rows, strict=True))
            for j in range(len(rows[0]))]


def ball_coefficients(rows, offset, cap):
    """Enumerate coefficients for ||offset + z rows||² <= cap in dimension two or four."""
    orthogonal, lengths, projections = gram_schmidt(rows)
    target = [-x for x in offset]
    levels = [dot(target, v) / d for v, d in zip(orthogonal, lengths, strict=True)]
    outside = dot(target, target) - sum(a*a*d for a, d in zip(levels, lengths, strict=True))
    coeff = [0] * len(rows)

    def visit(j, spent):
        if spent > cap:
            return
        if j < 0:
            yield tuple(coeff)
            return
        center = levels[j] - sum(coeff[k] * projections[k][j] for k in range(j+1, len(rows)))
        den = center.denominator
        limit = (cap - spent) * den**2 / lengths[j]
        reach = isqrt(limit.numerator // limit.denominator)
        low = -((reach - center.numerator) // den)
        high = (center.numerator + reach) // den
        for value in range(low, high + 1):
            coeff[j] = value
            yield from visit(j - 1, spent + (value - center)**2 * lengths[j])

    yield from visit(len(rows) - 1, outside)


def solve_by_projection(dual, direction, incumbent):
    """Find all the winners using the projected ball and Gaussian fibers."""
    imag = times_i(direction)
    scale = dot(direction, direction)
    projected = []
    for row in dual:
        vector = add_multiple([x * scale for x in row], direction, -dot(row, direction))
        projected.append(add_multiple(vector, imag, -dot(row, imag)))
    reduced, transform = fmpz_mat(projected).lll(transform=True)
    assert reduced == transform * fmpz_mat(projected)
    lifts = (transform * fmpz_mat(dual)).tolist()
    base, sections, kernel = [], [], []
    for projected_row, lift in zip(reduced.tolist(), lifts, strict=True):
        lift = list(map(int, lift))
        if any(projected_row):
            base.append(list(map(int, projected_row)))
            sections.append(lift)
        else:
            kernel.append(lift)
    assert len(base) == 4 and len(kernel) == 2
    # In rank two over Z[i], each marked line is square. Hence the first
    # canonical scale is min(projected minimum, full determinant scale).
    least, _ = exact_first_shell(base)
    gram = fmpz_mat(base) * fmpz_mat(base).transpose()
    cap = incumbent * scale**2
    assert 5*cap < 9*least and (5*cap)**4 < 9**4 * int(gram.det())
    winners = set()
    best = incumbent
    count = 0
    for coords in ball_coefficients(base, [0]*6, cap):
        count += 1
        offset = combination(coords, sections)
        for z in ball_coefficients(kernel, offset, best):
            word = tuple(add_multiple(offset, combination(z, kernel), 1))
            cost = dot(word, word)
            if not cost or cost > best:
                continue
            if cost < best:
                winners.clear()
                best = cost
            winners.add(word)
    return best, winners, count



def main():
    prime = 2**64 - 2**32 + 1
    root = pow(2, 48, prime)
    assert fmpz(prime).is_prime() and (root**2 + 1) % prime == 0
    # The Pythagorean triple supplies a genuine isotropic line in the zero fiber.
    t, k = 1499, 12
    triple = (t*t - k*k, 2*t*k, t*t + k*k)
    coefficients = [z * pow(triple[-1], -1, prime) % prime for z in triple]
    native = [d * pow(root, j, prime) % prime for d in coefficients for j in range(2)]
    dual = lll_rows(axes(6, prime) + [native])
    assert abs(int(fmpz_mat(dual).det())) == prime**5
    lifted_root = (root - (root**2 + 1) * pow(2 * root, -1, prime)) % prime**2
    assert (lifted_root**2 + 1) % prime**2 == 0
    hyperplane = [*coefficients[:2], -1]

    def reading(word):
        numerator = sum(
            weight * (word[2*j] + lifted_root * word[2*j + 1])
            for j, weight in enumerate(hyperplane)
        )
        assert numerator % prime == 0
        return numerator // prime % prime

    readings = [reading(row) for row in dual]
    pivot = next(j for j, value in enumerate(readings) if value)
    inverse = pow(readings[pivot], -1, prime)
    kernel = residue_kernel([v * inverse % prime for v in readings], pivot, prime)
    zero_fiber = lll_rows((fmpz_mat(kernel) * fmpz_mat(dual)).tolist())
    assert abs(int(fmpz_mat(zero_fiber).det())) == prime**6
    squared_cap = Fraction(prime**2, 1024)
    incumbent = min(dot(z, z) for z in dual)
    _, directions = affine_prefix(zero_fiber, [0]*6, squared_cap)
    measured, projected_winners, projections = solve_by_projection(dual, directions[0], incumbent)
    addresses = {reading(w) for w in projected_winners}

    minimum, winners = exact_first_shell(dual)
    assert Fraction(minimum, prime**2) == Fraction(5050168259095, prime)
    assert measured == minimum and projected_winners == winners
    assert len(addresses) == len(winners) == 4 and 0 not in addresses

    assert minimum <= squared_cap
    hits = set()
    for address in sorted(addresses):
        # The constant coordinate of the third lane has reading -1.
        anchor = [0, 0, 0, 0, -prime * address, 0]
        center, directions = affine_prefix(zero_fiber, anchor, squared_cap)
        assert reading(center) == address
        assert len(directions) == 2 and all(dot(z, z) < prime**2 for z in directions)
        span = directions + [times_i(z) for z in directions]
        assert fmpz_mat(span).rank() == 2
        homogeneous = span + [center, times_i(center)]
        assert fmpz_mat(homogeneous).rank() == 4
        for w in winners:
            if reading(w) == address:
                difference = add_multiple(w, center, -1)
                assert fmpz_mat(span + [difference]).rank() == 2
                assert fmpz_mat(homogeneous + [w]).rank() == 4
                hits.add(w)
    assert hits == winners
    print(f"Squared minimum {minimum // prime}/{prime}; four distinct nonzero addresses")
    print("Each affine Gaussian line retained its first word in a homogeneous plane")
    print(f"Whole-lattice projection recovered all four without supplied addresses from {projections} projected points")


if __name__ == "__main__":
    main()
