"""Exact inversion of a supplied reflected pair of quartic tags.

The instance has degree eight. All polynomial operations over the lower field
are exact. The selector receives the two elementary symmetric coefficients,
the energy cap and original native data, without an orientation or a word.
"""

from fractions import Fraction
from itertools import combinations, product
from math import isqrt

from dyadic_quartic_inverse import inverse, multiply, phi, rotate, sigma


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def subtract(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def interleave(even, odd):
    return tuple(v for pair in zip(even, odd, strict=True) for v in pair)


def unrotate(v):
    return (*v[1:], -v[0])


def reciprocal(x):
    if not any(x):
        raise ZeroDivisionError
    if len(x) == 1:
        return (Fraction(1, x[0]),)
    a, b = x[::2], x[1::2]
    denominator = subtract(multiply(a, a), rotate(multiply(b, b)))
    factor = reciprocal(denominator)
    return interleave(multiply(a, factor), tuple(-v for v in multiply(b, factor)))


def square_roots(x):
    """Exact square roots in Q[Y]/(Y^m+1), alternating even and odd powers."""
    n = len(x)
    if not any(x):
        return {(Fraction(0),) * n}
    if n == 1:
        a = Fraction(x[0])
        if a < 0:
            return set()
        u, v = isqrt(a.numerator), isqrt(a.denominator)
        if u * u != a.numerator or v * v != a.denominator:
            return set()
        return {(Fraction(u, v),), (-Fraction(u, v),)}
    c, d = x[::2], x[1::2]
    zero = (Fraction(0),) * (n // 2)
    if not any(d):
        found = {interleave(a, zero) for a in square_roots(c)}
        found.update(interleave(zero, b) for b in square_roots(unrotate(c)))
    else:
        found = set()
        # If a+Yb squares to c+Yd, then a²−Y²b² is a square root
        # of c²−Y²d², and 2ab=d. Here a,b,c,d are in the half field.
        norm = subtract(multiply(c, c), rotate(multiply(d, d)))
        for delta in square_roots(norm):
            half = tuple(Fraction(t, 2) for t in add(c, delta))
            for a in square_roots(half):
                if any(a):
                    b = tuple(Fraction(t, 2) for t in multiply(d, reciprocal(a)))
                    found.add(interleave(a, b))
    assert len(found) <= 2 and all(multiply(y, y) == x for y in found)
    return found


def symmetric_pair(word):
    n = len(word)
    w = phi(word)
    reflected = sigma(w, 1 + n)
    total, prod = add(w, reflected), multiply(w, reflected)
    assert not any(total[1::2]) and not any(prod[1::2])
    return total[::2], prod[::2]


def factor_pair(s, d):
    """Find integral roots whose conjugate is the other root of T²-sT+d."""
    a = tuple(Fraction(z, 2) for z in s)
    b_squared = unrotate(subtract(multiply(a, a), d))
    found = set()
    for b in square_roots(b_squared):
        full = interleave(a, b)
        if all(z.denominator == 1 for z in full):
            w = tuple(map(int, full))
            reflect = sigma(w, len(w) + 1)
            assert add(w, reflect)[::2] == s and multiply(w, reflect)[::2] == d
            found.add(w)
    return found


def evaluate(x, w, p):
    value = 0
    for a in reversed(x):
        value = (w * value + a) % p
    return value


def recover(s, d, p, omega, cap):
    n = 2 * len(s)
    if evaluate(d, pow(omega, 2, p), p) != 0:
        return set(), set(), 0, 0
    preimages, native = set(), set()
    inv_calls, unit_tests = 0, 0
    for w in factor_pair(s, d):
        for reflection in (1, n + 1):
            r = pow(omega, reflection, p)
            if evaluate(w, r, p):
                continue
            # w(f)(r)=0 implies f(r)=0 or f(r^-3)=0. Price both source ideals.
            for angle in (reflection, -3 * reflection):
                words, _, _, tests = inverse(w, cap, p, pow(omega, angle, p))
                inv_calls += 1
                unit_tests += tests
                for f in words:
                    assert symmetric_pair(f) == (s, d)
                    preimages.add(f)
                    g = sigma(f, angle)
                    assert evaluate(g, omega, p) == 0
                    assert 0 < sum(z * z for z in f) == sum(z * z for z in g) <= cap
                    native.add(g)
    return preimages, native, inv_calls, unit_tests


def norm_to_half(x):
    value = multiply(x, sigma(x, 1 + len(x)))
    assert not any(value[1::2])
    return value[::2]


def unpack_radix(value, degree, H):
    """Coefficients of a monic source polynomial in ascending degree."""
    width = len(value)
    remainder = list(value)
    remainder[0] -= H**degree
    coeffs = []
    for _ in range(degree):
        digits = tuple((z + H // 2) % H - H // 2 for z in remainder)
        coeffs.append(digits)
        remainder = [(z - d) // H for z, d in zip(remainder, digits)]
    if any(remainder):
        raise ArithmeticError("Packed norm exceeds the stated radix length")
    return [*coeffs, (1,) + (0,) * (width - 1)]


def orbit_polynomial(w, degree):
    n = len(w)
    coeffs = [(1,) + (0,) * (n - 1)]
    for j in range(degree):
        root = sigma(w, 1 + j * (2 * n // degree))
        after = [(0,) * n for _ in range(len(coeffs) + 1)]
        for i, a in enumerate(coeffs):
            after[i] = subtract(after[i], multiply(a, root))
            after[i + 1] = add(after[i + 1], a)
        coeffs = after
    assert all(all(not z for i, z in enumerate(a) if i % degree) for a in coeffs)
    return [a[::degree] for a in coeffs]


def split_gaussian_polynomial(coeffs, n):
    """Exact factorization in the full field, from the decoded Gaussian coefficients."""
    import sympy as sp
    from sympy.polys.domains import QQ

    variable = sp.Symbol("T")
    field = QQ.cyclotomic_field(2 * n)
    unit = field.unit ** (n // 2)
    terms = {(j,): field(a) + field(b) * unit for j, (a, b) in enumerate(coeffs)}
    poly = sp.Poly.from_dict(terms, (variable,), domain=field)
    roots = []
    for factor, multiplicity in poly.factor_list()[1]:
        if factor.degree() != 1:
            raise ArithmeticError("Expected the written orbit polynomial to split")
        leading, constant = factor.rep.to_list()
        descending = (-constant / leading).to_list()
        assert all(z.denominator == 1 for z in descending)
        root = tuple(int(z) for z in reversed(descending)) + (0,) * (
            n - len(descending)
        )
        roots.extend([root] * multiplicity)
    assert len(roots) == len(coeffs) - 1
    return roots


def full_tower(f, p, omega, cap):
    # This radix uses ONLY n,p,cap. All conjugates have l1 norm <= n² cap².
    # Every coefficient of every degree-d orbit polynomial is bounded by
    # (1+n²cap²)^d, including in the embedded lower-field coefficient basis.
    n = len(f)
    coeff_bound = (1 + n * n * cap * cap) ** (n // 2)
    H = p * (2 * coeff_bound // p + 1)
    w = phi(f)
    value = subtract((H,) + (0,) * (n - 1), w)
    degree = 1
    sizes = []
    while True:
        decoded = unpack_radix(value, degree, H)
        assert decoded == orbit_polynomial(w, degree)
        assert max(abs(z) for a in decoded for z in a) <= coeff_bound
        sizes.append((degree, max(abs(z).bit_length() for z in value)))
        if degree == n // 2:
            break
        value = norm_to_half(value)
        degree *= 2
    expected = {sigma(w, 1 + j * (2 * n // degree)) for j in range(degree)}
    obtained = split_gaussian_polynomial(decoded, n)
    assert set(obtained) == expected
    final_row = evaluate(value, pow(omega, degree, p), p)
    assert final_row == 0 and H % p == 0
    # After full splitting at least one root word can be sent into P by
    # the identity or tau, since <tau> fixes the Gaussian field.
    native = set()
    for candidate in obtained:
        if evaluate(candidate, omega, p) == 0:
            for angle in (1, -3):
                words, _, _, _ = inverse(candidate, cap, p, pow(omega, angle, p))
                native.update(sigma(x, angle) for x in words)
    assert native and all(
        evaluate(x, omega, p) == 0 and sum(z * z for z in x) == cap for x in native
    )
    print(
        "Input radix H and bit length; (relative degree, largest norm coordinate bits)",
        H,
        H.bit_length(),
        sizes,
    )
    print(
        "Final Gaussian norm, linear row, recovered quartic roots and native outputs",
        value,
        final_row,
        len(set(obtained)),
        len(native),
    )


def radial_energy_control(f, p, omega, minimum):
    n = len(f)
    degree = n // 2
    times_i = f
    for _ in range(n // 2):
        times_i = rotate(times_i)
    second = add(f, times_i)
    cap = 2 * minimum
    assert sum(a * a for a in second) == cap and any(second)
    # Both integers are set by n,p,cap, without reading either attained tag.
    Cw = (n * cap) ** 2
    C = (1 + Cw) ** degree
    step = p * (4 * Cw // p + 1)
    H = p * (max(2 * C, 2 * n * (step * cap + Cw)) // p + 1)
    origin = H**degree
    radius = 2 * degree * Cw * H ** (degree - 1)
    separation = degree * step * H ** (degree - 1)
    assert separation > 2 * radius and step % p == H % p == 0
    recovered = []
    for word in (f, second):
        energy = sum(z * z for z in word)
        base = H + step * energy
        w = phi(word)
        v = subtract((base,) + (0,) * (n - 1), w)
        while len(v) > 2:
            v = norm_to_half(v)
        assert evaluate(v, pow(omega, degree, p), p) == 0
        error_squared = (v[0] - base**degree) ** 2 + v[1] ** 2
        distance_squared = (v[0] - origin) ** 2 + v[1] ** 2
        assert error_squared <= radius**2
        # Decode before using any coefficient of the orbit polynomial.
        energies = []
        for candidate in range(1, cap + 1):
            center = (H + step * candidate) ** degree - origin
            if (center - radius) ** 2 <= distance_squared <= (center + radius) ** 2:
                energies.append(candidate)
        assert energies == [energy]
        restored = unpack_radix(v, degree, H + step * energies[0])
        assert restored == orbit_polynomial(w, degree)
        recovered.append((energies[0], distance_squared))
    assert recovered[0][0] == minimum and recovered[0][1] < recovered[1][1]
    print(
        "Energy-coded Gaussian test: cap, step, H bits, decoded energies, ordered squared-distance bits",
        cap,
        step,
        H.bit_length(),
        [e for e, _ in recovered],
        [d.bit_length() for _, d in recovered],
    )


def main():
    n, p, omega, cap = 8, 97, 8, 4
    f = (-1, 1, 0, 0, 0, 1, 0, 1)
    actual = [evaluate(sigma(f, a), omega, p) for a in (1, 1 + n, -3, -3 * (1 + n))]
    assert actual == [1, 94, 95, 0]
    # The original P_omega is asymmetric for this conductor action.
    # X-omega belongs to P_omega while its reflection evaluates to -2omega.
    assert (-2 * omega) % p != 0
    # Any scalar-twisted isometric reflection preserving P also preserves
    # P*bar(P) as an ideal, since its scalar must have c*bar(c)=1.
    ideal_rows = {omega, pow(omega, -1, p)}
    reflected_rows = {-z % p for z in ideal_rows}
    assert ideal_rows.isdisjoint(reflected_rows)
    s, d = symmetric_pair(f)
    preimages, native, calls, tests = recover(s, d, p, omega, cap)
    targets = {phi(f), sigma(phi(f), 1 + n)}
    assert factor_pair(s, d) == targets and len(targets) == 2
    orbit = set()
    for start in (f, sigma(f, 1 + n)):
        x = start
        for _ in range(2 * n):
            orbit.add(x)
            x = rotate(x)
    assert len(orbit) == 4 * n and preimages == orbit and len(native) == 2 * n
    # Through grade three every word uses distinct signed unit positions.
    powers = [pow(omega, i, p) for i in range(n)]
    lower = []
    for grade in range(1, cap):
        lower.append(
            sum(
                sum(t * powers[i] for i, t in zip(indices, signs)) % p == 0
                for indices in combinations(range(n), grade)
                for signs in product((-1, 1), repeat=grade)
            )
        )
    assert lower == [0, 0, 0]
    # A repeated-root and a nonsquare lower discriminant exercise both failures
    # of the generic two-distinct-integral-root case.
    one = (1, 0, 0, 0)
    assert factor_pair((2, 0, 0, 0), one) == {(1, 0, 0, 0, 0, 0, 0, 0)}
    # b²=-3 is insoluble in Q(zeta_8), whose quadratic subfields have
    # square classes -1, 2 and -2. With a=0 this means d=3Y.
    assert factor_pair((0, 0, 0, 0), (0, 3, 0, 0)) == set()
    print(
        "Native n,p,omega,cap; original and three conjugate residues",
        (n, p, omega, cap),
        actual,
    )
    print(
        "Half-degree sum, product, linear product check",
        s,
        d,
        evaluate(d, pow(omega, 2, p), p),
    )
    print("Exact quartic roots", sorted(targets))
    print(
        "Unit inverse calls, image tests, reflected-orbit preimages, native outputs",
        calls,
        tests,
        len(preimages),
        len(native),
    )
    print(
        "Full lower native grade counts, verified native minimum",
        lower,
        min(native),
    )
    full_tower(f, p, omega, cap)
    radial_energy_control(f, p, omega, cap)


if __name__ == "__main__":
    main()
