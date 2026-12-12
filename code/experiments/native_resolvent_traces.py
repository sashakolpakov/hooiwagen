"""Read colliding native split sites from supplied reciprocal traces."""

from itertools import combinations, product
from math import gcd

from flint import fmpz_mod_poly_ctx, nmod_mat

N, P, ROOT, H = 32, 193, 125, 10
MOD = P**H
FIELD_POLYS = fmpz_mod_poly_ctx(P)


def root_lift():
    value = ROOT
    for k in range(1, H + 1):
        precision = P**k
        derivative = N * pow(value, N - 1, P) % P
        error = (pow(value, N, precision * P) + 1) // precision
        value += (-error * pow(derivative, -1, P) % P) * precision
    assert pow(value, N, P * MOD) == P * MOD - 1
    return value


def direct_grade_audit():
    powers = [pow(ROOT, i, P) for i in range(N)]
    count = 0
    for grade in (1, 2, 3):
        found = sum(
            sum(sign * powers[j] for j, sign in zip(sites, signs)) % P == 0
            for sites in combinations(range(N), grade)
            for signs in product((1, -1), repeat=grade)
        )
        if grade < 3:
            assert found == 0
        else:
            count = found
    assert count == 192
    return count


def measure(roots, lifted_values, t, c, orders):
    coordinates = []
    for root, value in zip(roots, lifted_values):
        denominator = (value + P * (t * root + c)) % (P * MOD)
        if denominator % P:
            coordinates.append(P * pow(denominator, -1, MOD) % MOD)
        else:
            normalized = denominator // P
            if normalized % P == 0:
                return None
            coordinates.append(pow(normalized, -1, MOD))
    return [sum(pow(u, k, MOD) for u in coordinates) % MOD for k in orders]


def solve_two(matrix, vector, modulus):
    (a, b), (c, d) = matrix
    e, f = vector
    det = (a * d - b * c) % modulus
    if gcd(det, modulus) > 1:
        return None
    inv = pow(det, -1, modulus)
    return ((d * e - b * f) * inv % modulus, (a * f - c * e) * inv % modulus)


def roots_mod_p(poly):
    return [int(root) for root, _mult in poly.roots()]


def consecutive(samples):
    a, b, c, d = samples
    solution = solve_two(((a, b), (b, c)), (-c, -d), MOD)
    if solution is None:
        return set()
    constant, linear = solution
    poly = FIELD_POLYS([constant, linear, 1])
    result = set()
    for u in roots_mod_p(poly):
        slope = (2 * u + linear) % P
        if not slope:
            continue
        for k in range(1, H):
            precision = P**k
            error = ((u * u + linear * u + constant) // precision) % P
            u += (-error * pow(slope, -1, P) % P) * precision
        assert (u * u + linear * u + constant) % MOD == 0
        if u % P:
            result.add(u)
    return result


def scattered(orders, samples):
    """Eliminate a ratio at s=2, enumerate all simple unit pairs and lift."""
    k, ell = orders
    a, b = (v % P for v in samples)
    g = gcd(k, ell)
    z = FIELD_POLYS.gen()
    relation = b ** (k // g) * (1 + z**k) ** (ell // g)
    relation -= a ** (ell // g) * (1 + z**ell) ** (k // g)
    if relation.is_zero():
        # For distinct positive orders and nonzero data, the two factors
        # have different lowest positive terms. All-zero data imply
        # (v/u)^(ell-k)=1 and a singular Jacobian.
        assert not (a or b)
        return set()
    result = set()
    for ratio in roots_mod_p(relation):
        if not ratio:
            continue
        q, rhs = (k, a) if a else (ell, b)
        den = (1 + pow(ratio, q, P)) % P
        if not den:
            continue
        for u0 in roots_mod_p(z**q - rhs * pow(den, -1, P)):
            u, v = u0, ratio * u0 % P
            if not u or any(
                (pow(u, i, P) + pow(v, i, P) - w) % P for i, w in zip(orders, samples)
            ):
                continue
            jac = tuple((i * pow(u, i - 1, P), i * pow(v, i - 1, P)) for i in orders)
            if solve_two(jac, (0, 0), P) is None:
                continue
            for digit in range(1, H):
                precision = P**digit
                errors = []
                for i, w in zip(orders, samples):
                    value = (
                        w - pow(u, i, P * precision) - pow(v, i, P * precision)
                    ) % (P * precision)
                    assert value % precision == 0
                    errors.append(value // precision)
                du, dv = solve_two(jac, errors, P)
                u += du * precision
                v += dv * precision
            assert all(
                (pow(u, i, MOD) + pow(v, i, MOD) - w) % MOD == 0
                for i, w in zip(orders, samples)
            )
            result.update((u, v))
    return result


def recovered_values(us, root, t, c):
    return {(pow(u, -1, MOD) - t * root - c) % MOD for u in us}


def noisy_rational(samples, num_degree, den_degree):
    rows = []
    for c, response in samples:
        numer = [pow(c, j, P) for j in range(num_degree + 1)]
        denom = [-response * pow(c, j, P) % P for j in range(den_degree + 1)]
        rows.append(numer + denom)
    basis, dimension = nmod_mat(rows, P).nullspace()
    if not dimension:
        return None
    coeffs = [int(basis[i, 0]) for i in range(num_degree + den_degree + 2)]
    a = FIELD_POLYS(coeffs[: num_degree + 1])
    b = FIELD_POLYS(coeffs[num_degree + 1 :])
    if b.is_zero():
        return None
    content = a.gcd(b)
    return a // content, b // content


def digit_arm(roots, lifted_values, t, depth):
    """Each round uses only one digit at a different order, with wrong reports."""
    shifts = range(29)
    allowance = 6
    prefixes = []
    for r in range(depth):
        k = r + 1
        data = []
        for c in shifts:
            measured = measure(roots, lifted_values, t, c, (k,))
            # Use the written word only on the sensor side. The offset pattern
            # corrupts different shifts in different rounds.
            report = 0 if measured is None else measured[0] // (P**r) % P
            if (c + 3 * r) % 7 == 0:
                report = (report + c + r + 1) % P
            if r:
                if any((c + d) % P == 0 for d in prefixes):
                    continue
                modulus = P ** (r + 1)
                base = sum(pow(c + d, -k, modulus) for d in prefixes) % modulus
                report = (report - base // (P**r)) % P
                for d in prefixes:
                    report = report * pow(c + d, k + 1, P) % P
            data.append((c, report))
        if not r:
            fitted = noisy_rational(data, 1 + allowance, 2 + allowance)
            if fitted is None:
                return set()
            _num, den = fitted
            prefixes = [(-v) % P for v in roots_mod_p(den)]
            if len(prefixes) != 2:
                return set()
        else:
            degree = (len(prefixes) - 1) * (k + 1)
            assert len(data) > degree + 2 * allowance
            fitted = noisy_rational(data, degree + allowance, allowance)
            if fitted is None:
                return set()
            num, den = fitted
            if den.degree() != 0:
                return set()
            poly = num * pow(int(den[0]), -1, P)
            digits = []
            for j, d in enumerate(prefixes):
                scale = -k
                for i, v in enumerate(prefixes):
                    if i != j:
                        scale = scale * pow(v - d, k + 1, P) % P
                digits.append(int(poly(-d % P)) * pow(scale, -1, P) % P)
            prefixes = [d + (P**r) * digit for d, digit in zip(prefixes, digits)]
    return set(prefixes)


def main():
    count = direct_grade_audit()
    alpha = root_lift()
    roots = [pow(alpha, j, P * MOD) for j in range(1, 2 * N, 2)]
    lifted_values = [
        (1 - pow(r, 8, P * MOD) + pow(r, 10, P * MOD)) % (P * MOD) for r in roots
    ]
    zero_sites = [j for j, value in enumerate(lifted_values) if value % P == 0]
    assert zero_sites == [0, N // 2] and lifted_values[0] == lifted_values[N // 2]
    target = lifted_values[0] // P
    assert P ** (2 * (H + 1)) > 27**N
    print(
        f"n={N}, p={P}, omega={ROOT}, minimum 3, {count} original minima; two identical zero-site readings"
    )
    cons_orders = tuple(range(H, H + 4))
    other_orders = (H, H + 3)
    reported = []
    for t in (0, 1):
        for c in range(3):
            data = measure(
                roots, lifted_values, t, c, sorted(set(cons_orders + other_orders))
            )
            if data is None:
                continue
            readings = dict(zip(sorted(set(cons_orders + other_orders)), data))
            cs = recovered_values(
                consecutive([readings[k] for k in cons_orders]), alpha, t, c
            )
            sc = recovered_values(
                scattered(other_orders, [readings[k] for k in other_orders]),
                alpha,
                t,
                c,
            )
            reported.append((t, c, len(cs), target in cs, len(sc), target in sc))
    assert not any(ok for t, _c, _m, ok, _r, _s in reported if not t)
    assert any(ok and other for _t, _c, _m, ok, _r, other in reported)
    print(
        f"Full traces through {H} digits; each arm is (angular, scalar, consecutive list, hit, scattered list, hit)"
    )
    print(reported)
    joint_depth = 0
    while P ** (2 * len(zero_sites) * (joint_depth + 1)) <= 27**N:
        joint_depth += 1
    assert joint_depth == 5
    decoded = digit_arm(roots, lifted_values, 1, joint_depth)
    expected = {
        (lifted_values[j] // P + roots[j]) % (P**joint_depth) for j in zero_sites
    }
    assert decoded == expected
    assert not digit_arm(roots, lifted_values, 0, joint_depth)
    print(
        f"Digit-only control: 29 scalar shifts, five different orders, up to six bad reports "
        f"per level. Both prefixes recovered; joint ideal index p^{2 * (joint_depth + 1)}."
    )


if __name__ == "__main__":
    main()
