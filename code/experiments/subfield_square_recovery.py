"""Recover lower-field centers of a square tag and its positive profile.

Historical examples supply their off-field parts. The degree-four example
enumerates its off-field parts via rational Fourier prefix feasibility.
"""

from itertools import product

from sympy import Matrix, Poly, zeros

from dyadic_counterexample import make_gram
from dyadic_quartic_inverse import multiply, sigma as automorphism
from fourier_square_candidates import field_roots, prefix_candidates


def scalar(n, exponent):
    turns, site = divmod(exponent, n)
    return Matrix([(-1)**(turns % 2) if j == site else 0 for j in range(n)])


def mul(a, b):
    return Matrix(multiply(a, b))


def bar(a):
    return Matrix(automorphism(a, -1))


def off(a, stride):
    return Matrix([x if j % stride else 0 for j, x in enumerate(a)])


def recover_centers(z, w, stride):
    """Solve the off-field norm equation when its rational matrix has full rank."""
    n = z.rows
    assert off(z, stride) == z and off(w, stride) == w and bar(w) == w
    field = [scalar(n, j) for j in range(0, n, stride)]
    real = [field[0]] + [b + bar(b) for b in field[1:len(field)//2]]
    columns = [mul(y, bar(z)) + mul(bar(y), z) for y in field]
    columns.extend(-2 * mul(a, w) for a in real)
    matrix = Matrix.hstack(*columns)
    rhs = off(mul(w, w) - mul(z, bar(z)), stride)
    rows = list(matrix.T.rref()[1])
    assert len(rows) == matrix.cols  # The generic recovery condition.
    minor = matrix[rows, :]
    centers = minor.inv() * rhs[rows, :]
    assert matrix * centers == rhs
    u = z + Matrix.hstack(*field) * centers[:len(field), :]
    profile = w + Matrix.hstack(*real) * centers[len(field):, :]
    assert mul(u, bar(u)) == mul(profile, profile)
    return u, profile, matrix.cols, minor.det()


def gaussian_rank_two(z, w):
    """Solve the two independent off-field equations and the scalar quadratic over Q."""
    n = z.rows
    stride = n // 2
    one, i = scalar(n, 0), scalar(n, stride)
    matrix = Matrix.hstack(z + bar(z), mul(i, bar(z) - z), -2*w)
    if matrix.rank() != 2:
        return []
    difference = mul(w, w) - mul(z, bar(z))
    try:
        coordinates, parameters = matrix.gauss_jordan_solve(off(difference, stride))
    except ValueError:
        return []
    real, imag, mean = coordinates
    quadratic = Poly(real**2 + imag**2 - mean**2 - difference[0], parameters[0])
    if quadratic.is_zero:
        return []
    completions = []
    for root in quadratic.ground_roots():
        a, b, energy = coordinates.subs(parameters[0], root)
        if energy > 0:
            u = z + a*one + b*i
            profile = w + energy*one
            assert mul(u, bar(u)) == mul(profile, profile)
            completions.append((u, profile))
    return completions


def historical(v, factor, stride, expected_minor, energy, congruence=None):
    n = v.rows
    # Fixture setup supplies only these two off-field parts to reconstruction.
    z = off(mul(factor, mul(v, v)), stride)
    w = off(mul(factor, mul(v, bar(v))), stride)
    u, profile, rank, minor = recover_centers(z, w, stride)
    roots = field_roots([tuple(u)], factor)
    assert {tuple(x) for x in roots} == {tuple(v), tuple(-v)}
    assert minor == expected_minor
    for x in roots:
        assert all(k.is_Integer for k in x)
        assert mul(factor, mul(x, x)) == u and mul(factor, mul(x, bar(x))) == profile
        assert profile[0] == energy
        if congruence:
            p, omega = congruence
            assert sum(k * pow(omega, j, p) for j, k in enumerate(x)) % p == 0
            assert x.dot(x) == energy
        else:
            assert (x.T * Matrix(make_gram()) * x)[0] == energy
    print(f"historical n={n} index={stride} off_field_parts=supplied "
          f"rational_rank={rank} minor={minor} field_roots={len(roots)} "
          f"lattice_verified=True energy={energy}")


def small_fourier_replay():
    n, bound = 4, 2
    # F=Q(i). For energy <=2, an integral word is a signed coordinate or a
    # signed pair. Its square has off part zero or a single doubled monomial.
    # Its positive profile has off part zero or a sum of two signed monomials.
    # Both therefore have mean embedding modulus <=2.
    candidates, counts = prefix_candidates(n, bound)
    off_parts = [Matrix(v) for v in candidates if not any(v[::2])]
    real_parts = [w for w in off_parts if w == bar(w)]
    one, i = scalar(n, 0), scalar(n, n//2)
    tags = set()
    for energy in range(1, bound + 1):
        # The mean of |u| is energy. Its Gaussian center has modulus <=energy.
        for a, b in product(range(-energy, energy+1), repeat=2):
            if a*a + b*b > energy*energy:
                continue
            y = a * one + b * i
            for z in off_parts:
                u = y + z
                modulus = mul(u, bar(u))
                for w in real_parts:
                    profile = energy * one + w
                    if mul(profile, profile) == modulus:
                        tags.add(tuple(u))
    recovered = set()
    for x in field_roots(sorted(tags), one):
        if all(k.is_Integer for k in x) and 0 < x.dot(x) <= bound:
            assert tuple(mul(x, x)) in tags
            recovered.add(tuple(x))
    direct = {v for v in product((-1, 0, 1), repeat=n) if 0 < sum(x*x for x in v) <= 2}
    assert recovered == direct and len(recovered) == 32
    print(f"tiny n=4 off_field_parts=enumerated accepted_fourier_prefixes={counts} "
          f"off_tags={len(off_parts)} off_profiles={len(real_parts)} "
          f"completed_tags={len(tags)} verified_words={len(recovered)} energy_cap={bound}")


def rank_two_fourier_replay():
    n = 8
    phase = scalar(n, 1)
    candidates, counts = prefix_candidates(n, 1, zero_sites=(0, n//2))
    # At Fourier mean <= 1, AM-GM and integrality of the norm force every
    # nonzero conjugate to have modulus one. Parseval then gives a signed unit.
    residuals = [Matrix(v) for v in candidates if sum(x*x for x in v) <= 1]
    real_residuals = [w for w in residuals if bar(w) == w]
    tags = {}
    for z, w in product(residuals, real_residuals):
        for u, profile in gaussian_rank_two(z, w):
            tags[tuple(u)] = profile
    recovered = set()
    for x in field_roots(sorted(tags), phase):
        tag = tuple(mul(phase, mul(x, x)))
        if all(y.is_Integer for y in x) and mul(x, bar(x)) == tags[tag]:
            recovered.add(tuple(x))
    expected = {tuple(scalar(n, j)) for j in range(2*n)}
    assert recovered == expected
    print(f"regular n={n} off_field_parts=enumerated linear_rank=2 "
          f"accepted_prefixes={counts} residual_cap=1 field_tags={len(tags)} "
          f"verified_minimizers={len(recovered)} minimum=1")


if __name__ == "__main__":
    small_fourier_replay()
    rank_two_fourier_replay()
    one = scalar(16, 0)
    weight = Matrix(make_gram())[:, 0]
    historical(one - scalar(16, 1) + scalar(16, 3), weight, 4, -104704, 10)
    historical(one - scalar(16, 2) + scalar(16, 3), weight, 4, -512, 10)
    native = sum((scalar(128, j) for j in (0, 1, 10, 14, 106)), zeros(128, 1))
    historical(native, scalar(128, 0), 8, 442368, 5, (6394600193, 2277866849))
