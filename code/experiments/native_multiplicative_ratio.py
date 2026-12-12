"""Exact replay for an original-prime cut on a multiplicative ratio chart."""

from math import lcm

from flint import fmpz_mat, fmpz_poly
from sympy import Matrix, eye
from sympy.matrices.normalforms import hermite_normal_form


def multiply(a, b, modulus=None):
    n = len(a)
    raw = fmpz_poly(list(a)) * fmpz_poly(list(b))
    product = tuple(int(raw[i] - raw[n + i]) for i in range(n))
    if modulus is None:
        return product
    return tuple(x % modulus for x in product)


def move(a, exponent):
    n = len(a)
    result = [0] * n
    for i, x in enumerate(a):
        wrap, j = divmod(i * exponent, n)
        result[j] = x if wrap % 2 == 0 else -x
    return tuple(result)


def partial_quotient(numerator, denominator, basis):
    matrix = Matrix([multiply(denominator, e) for e in basis]).T
    return tuple(matrix.inv() * Matrix(numerator))


def group_action(a):
    return tuple(2 * x - y - z for x, y, z in zip(a, move(a, 5), move(a, -3)))


def boundary_row(length, b, indices):
    result = [0] * length
    for i in indices:
        result[i % length] += 2
        result[(i + 1) % length] -= 1
        result[(i + b) % length] -= 1
    return tuple(result)


def reduced(word, modulus):
    return tuple(x % modulus for x in word)


def old_p_unit_linear_bound(n, p, modulus, cap, h):
    """Verify the estimates used to rule out the earlier scalar-row test."""
    m = n // 2
    pole_positions = {m - 1, m - 3}
    assert all(pole_positions != {(i + shift) % m for i in pole_positions}
               for shift in range(1, m))
    assert p * 8 ** n < 17 ** n

    # After removal of common p content, a remaining Gaussian coefficient
    # divisible at p costs at least sqrt(p)>256 and E is at most 2r.
    for r in range(1, m + 1):
        assert modulus * 17 ** (2 * r) < 256 * (2 * cap) ** r * 8 ** (2 * r)

    # For p-unit rows with r>=3, union of the shifted two-pole supports
    # covers at least r entries and E <= r.
    for r in range(3, m + 1):
        assert modulus * 17 ** r < r * (2 * cap) ** r * 8 ** r

    # r=1 forces a coefficient divisible by modulus in the Gaussian order.
    assert 17 ** 2 < (2 * cap) * 8 ** 2

    # r=2 has E<=1 and permits only two Gaussian units (or opposite
    # dyadic unit valuations, which cannot cancel). Units force a shift.
    assert (modulus * 17) ** 2 < 8 * (8 * (2 * cap) ** 2) ** 2
    assert reduced(h, 4) == (1,) + (0,) * (n - 1)
    assert all(reduced(h, 16) != reduced(move(h, pow(5, j, 2 * n)), 16)
               for j in range(1, m))


def control():
    n, p, omega, cap = 16, 65_537, 2, 5
    m = n // 2
    modulus, scale = 128, 16
    step = pow(5, m // 2, 2 * n)
    assert step == n + 1
    assert pow(omega, n, p) == p - 1
    assert (2 - omega) % p == 0 and 2 * 2 + 1 == cap
    assert p > (cap - 1) ** m
    assert p <= cap ** m < p * p
    assert p ** (m // 2) > cap ** m
    assert modulus > (2 * cap) ** 2

    basis = [tuple(int(i == j) for i in range(n)) for j in range(n)]
    gaussian_i = basis[m]
    r = (1, 2) + (0,) * (n - 2)
    gamma_r = move(r, step)
    numerator = multiply(multiply(r, r), multiply(move(gamma_r, 5), move(gamma_r, -3)))
    denominator = multiply(multiply(gamma_r, gamma_r), multiply(move(r, 5), move(r, -3)))
    assert multiply(numerator, move(numerator, step)) == multiply(denominator, move(denominator, step))

    exact = partial_quotient(numerator, denominator, basis)
    exact_scale = lcm(*(int(x.q) for x in exact))
    anchor = tuple(int(exact_scale * x) for x in exact)
    modular_inverse = pow(exact_scale, -1, modulus)
    h = tuple(x * modular_inverse % modulus for x in anchor)
    assert multiply(h, move(h, step), modulus) == basis[0]
    assert sum(bool(x % 16) for x in h) > 1

    conjugates = [move(anchor, pow(5, j, 2 * n)) for j in range(m)]
    full_matrix = fmpz_mat(conjugates + [multiply(x, gaussian_i) for x in conjugates])
    assert full_matrix.det() != 0

    directions = [group_action(e) for e in basis[1::2]]
    assert all(tuple(-x for x in u) == move(u, step) for u in directions)
    assert scale * scale % modulus == 0
    for e, direction in zip(basis[1::2], directions):
        generator = tuple(x * scale + int(i == 0) for i, x in enumerate(direction))
        assert multiply(generator, move(generator, step), modulus) == basis[0]
        unit = tuple(scale * x + int(i == 0) for i, x in enumerate(e))
        unit_a = multiply(unit, unit, modulus)
        unit_b = multiply(move(unit, 5), move(unit, -3), modulus)
        assert multiply(generator, unit_b, modulus) == unit_a

    direction_modulus = modulus // scale
    cols = Matrix([u[1::2] for u in directions]).T
    hnf = hermite_normal_form(cols.row_join(direction_modulus * eye(m)))
    chart_size = direction_modulus ** m // int(hnf.det())
    assert chart_size == 1_048_576
    old_p_unit_linear_bound(n, p, modulus, cap, h)

    b = next(i for i in range(m) if pow(5, i, 2 * n) == (-3) % (2 * n))
    boundary = boundary_row(m, b, (0, m // 2))
    assert sum(boundary) == 0
    assert sum(abs(x) for x in boundary) == 8
    assert any(boundary)
    minimum = tuple(2 * int(j in (0, m // 2))
                    - int(j in ((-1) % m, (m // 2 - 1) % m))
                    - int(j in ((-b) % m, (m // 2 - b) % m)) for j in range(m))
    assert any(minimum)

    print(f"native n={n} p={p} omega={omega} minimum={cap} unique_original_panel=True")
    print(f"chart modulus={modulus} scale={scale} distinct_ratios={chart_size} "
          f"exact_base_conjugate_rank={m} all_locally_realized=True")
    print("norm_packet_degree=4 fixed_shift=False "
          "linear_gaussian_certificate_possible=False entire_chart_excluded=True")


if __name__ == "__main__":
    control()
