"""Recover two conductor lines from a quadratic equation on expanded native words."""

from itertools import combinations, product
from math import gcd

from flint import fmpq_poly, fmpz

N, BASE, AUX = 32, 30, 193
M = N // 2
Y = fmpq_poly([0, 1])
ONE = fmpq_poly([1])
MODULUS = Y**M + 1


def mul(x, y):
    return x * y % MODULUS


def tau(x):
    return fmpq_poly([c * (-1) ** j for j, c in enumerate(x.coeffs())])


def words(prime, budget):
    """Native images of two signed inverse digits on opposite parities."""
    for ev, odd in product(range(0, N, 2), range(1, N, 2)):
        for first, second in product((-1, 1), repeat=2):
            u = [0] * N
            u[ev], u[odd] = first, second
            w = [BASE * u[i] - (u[i - 1] if i else -u[-1]) for i in range(N)]
            assert sum(x * pow(BASE, j, prime) for j, x in enumerate(w)) % prime == 0
            if budget < sum(x * x for x in w) <= 2 * budget:
                yield fmpq_poly(w[::2]), fmpq_poly(w[1::2])


def lift(a, b):
    return (mul(b, tau(b)), mul(a, tau(b)), mul(b, tau(a)), mul(a, tau(a)))


def residue(x, eta):
    return int(x(eta)) % AUX  # input rows are integral


def reduced_row(a, b, theta, degree):
    x, y, z, w = (
        residue(a, theta),
        residue(b, theta),
        residue(a, -theta),
        residue(b, -theta),
    )
    return [
        (x**i * y ** (degree - i) * z**j * w ** (degree - j)) % AUX
        for i in range(degree + 1)
        for j in range(degree + 1)
    ]


def basis_indices(rows):
    pivots = {}
    indices = []
    for i, values in enumerate(rows):
        row = list(values)
        for p in sorted(pivots):
            if row[p]:
                row = [(x - row[p] * y) % AUX for x, y in zip(row, pivots[p])]
        p = next((j for j, x in enumerate(row) if x), None)
        if p is not None:
            pivots[p] = [x * pow(row[p], -1, AUX) % AUX for x in row]
            indices.append(i)
    return indices


def det3(rows):
    a, b, c = rows
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    ) % MODULUS


def triple_form(rows):
    return [(-1) ** j * det3([r[:j] + r[j + 1 :] for r in rows]) for j in range(4)]


def pullback(row):
    a, b, c, d = row
    return (-mul(d, Y**2), -mul(c, Y), mul(b, Y), a)


def value(row, features):
    return sum((x * y for x, y in zip(row, features)), fmpq_poly()) % MODULUS


def rational_roots_on_intersection(h, k):
    # The fixture admits a rational slope. One such root and its rotation exhaust the quadratic.
    p, q, r, s = h
    u, v, w, t = k
    coeffs = [
        (p * w - u * r) % MODULUS,
        (p * t + q * w - u * s - v * r) % MODULUS,
        (q * t - v * s) % MODULUS,
    ]
    combined = fmpq_poly()
    for i in range(M):
        combined = combined.gcd(fmpq_poly([c[i] for c in coeffs]))
    if combined.degree() < 1:
        return []
    return [fmpq_poly([x]) for x, _ in combined.roots() if x]


def main():
    prime = BASE**N + 1
    budget = BASE**2 + 1
    assert fmpz(prime).is_prime() and pow(BASE, N, prime) == prime - 1
    source = list(words(prime, budget))
    features = [lift(a, b) for a, b in source]
    eta = next(z for z in range(1, AUX) if pow(z, M, AUX) == AUX - 1)
    bases = [
        basis_indices([reduced_row(a, b, eta, d) for a, b in source]) for d in (1, 2)
    ]
    assert list(map(len, bases)) == [4, 8]
    chosen = [features[i] for i in bases[1]]
    tests = 0
    for triple in combinations(chosen, 3):
        tests += 1
        h = triple_form(triple)
        if not any(h):
            continue
        k = pullback(h)
        if any(value(h, row) and value(k, row) for row in chosen):
            continue
        roots = rational_roots_on_intersection(h, k)
        if not roots:
            continue
        if any(value(h, row) and value(k, row) for row in features):
            continue
        assert len(roots) == 1
        z = roots[0]
        other = Y / z[0]
        for slope in (z, other):
            row = lift(slope, ONE)
            assert not value(h, row) and not value(k, row)
            assert all(a != mul(slope, b) for a, b in source)
        # Price a real physical lift on the acquired rational line. Its signed rotation prices the second.
        num, den = int(z.numer()[0]), int(z.denom())
        assert gcd(num, den) == 1 and (num + BASE * den) % prime == 0
        cost = num * num + den * den
        # A native point on this line has even/odd components (num*w,den*w), w integral by Bezout.
        assert cost == budget
        # Independent global certificate in the input ideal (BASE-X)R.
        assert 2 * (BASE - 1) ** 2 > cost
        print(
            f"n={N}, prime bits={prime.bit_length()}, cap={budget}, expanded cap={2 * budget}"
        )
        print(
            f"{len(source)} strictly longer sources, feature ranks 4 and 8, {tests} triple trials"
        )
        print(
            f"Recovered slopes {z}, {other}; no source on either line; squared minimum {cost}."
        )
        return
    raise AssertionError("No certified covering pair of sublines")


if __name__ == "__main__":
    main()
