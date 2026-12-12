"""Check local Gaussian digits at three and at a native split prime power."""

from itertools import product
from math import isqrt
from random import Random

from dyadic_quartic_inverse import multiply, phi, sigma
from powered_rotation_tag import evaluate, hensel_root
from reflected_quartic_pair import orbit_polynomial


def ternary_shape():
    n = 8
    b = n // 2
    profiles = {}
    for f in product(range(3), repeat=n):
        norm = tuple(z % 3 for z in multiply(f, sigma(f, -1)))
        w = tuple(z % 3 for z in phi(f))
        assert w == tuple(z % 3 for z in sigma(norm, 3))
        assert w[0] == sum(x * x for x in f) % 3 and w[b] == 0
        profiles[w] = f
    polynomials = set()
    for w in profiles:
        coeffs = orbit_polynomial(w, b)
        assert all(imag % 3 == 0 for _, imag in coeffs)
        polynomials.add(tuple(real % 3 for real, _ in coeffs))

    # Each polynomial of degree four over F3 gets all its rational irreducible
    # factors from this list when its degree divides four. Test the asserted
    # single-factor shapes by explicit monic factorization in this tiny case.
    def divisible(f, g):
        a = list(f)
        while len(a) >= len(g):
            shift, lead = len(a) - len(g), a[-1]
            for j, value in enumerate(g):
                a[j + shift] = (a[j + shift] - lead * value) % 3
            a.pop()
        return not any(a)

    factors = []
    shapes = set()
    for degree in (1, 2, 4):
        for digits in product(range(3), repeat=degree):
            g = (*digits, 1)
            if any(divisible(g, lower) for lower in factors if len(lower) < len(g)):
                continue
            factors.append(g)
            power = [1]
            for _ in range(b // degree):
                expanded = [0] * (len(power) + degree)
                for j, x in enumerate(power):
                    for k, y in enumerate(g):
                        expanded[j + k] += x * y
                power = [a % 3 for a in expanded]
            shapes.add(tuple(power))
    assert len(profiles) == 3**b and polynomials == shapes
    print("degree 8, ternary words, norm profiles and exact polynomial shapes")
    print(3**n, len(profiles), len(shapes))


def fit_three_moments(targets, s, p, depth, rng):
    """Random prefix in the finite replay, followed by a solved cubic and Hensel."""
    for _ in range(2000):
        prefix = [rng.randrange(1, p) for _ in range(s - 3)]
        sums = [
            (t - sum(pow(x, k, p) for x in prefix)) % p
            for k, t in enumerate(targets, 1)
        ]
        a, u, v = sums
        b = ((a * a - u) * pow(2, -1, p)) % p
        c = ((v - a * u + b * a) * pow(3, -1, p)) % p
        roots = [x for x in range(1, p) if (((x - a) * x + b) * x - c) % p == 0]
        if len(roots) == 3:
            break
    else:
        raise AssertionError("No smooth cubic found within the replay budget")

    entries = prefix + roots
    modulus = p
    for _ in range(1, depth):
        next_mod = modulus * p
        errors = []
        for k, target in enumerate(targets, 1):
            residual = (target - sum(pow(x, k, next_mod) for x in entries)) % next_mod
            assert residual % modulus == 0
            errors.append((residual // modulus) * pow(k, -1, p) % p)
        # Invert the transposed Vandermonde by evaluating the three
        # degree-two Lagrange polynomials against the residual moments.
        for k, root in enumerate(roots):
            u, v = roots[(k + 1) % 3], roots[(k + 2) % 3]
            numerator = errors[2] - (u + v) * errors[1] + u * v * errors[0]
            digit = numerator * pow((root - u) * (root - v), -1, p) % p
            entries[s - 3 + k] += digit * modulus
        modulus = next_mod
    assert all(
        sum(pow(x, k, modulus) for x in entries) % modulus == t % modulus
        for k, t in enumerate(targets, 1)
    )
    return entries


def split_prime_replay():
    n, p, omega, depth, grade = 32, 257, 11, 4, 1
    b, s, h = n // 2, n // 2 - 4, 3
    upper_root = isqrt(p) + 1
    assert (p - 1) ** s > p**h * (
        ((h - 1) * upper_root + 1) ** s + p ** (h - 1) * (h - 1) ** s
    )
    root, m = hensel_root(n, p, omega, depth)
    cycles = [
        [pow(root, (sign * pow(-3, j, 2 * n)) % (2 * n), m) for j in range(b)]
        for sign in (1, -1)
    ]
    source = Random(20261204)
    mask = [source.randrange(-1, 2) for _ in range(n)]
    c = list(mask)
    c[0] += 3 * (-evaluate(c, omega, p) * pow(3, -1, p) % p)
    offsets = [[evaluate(c, point, m) for point in cycle] for cycle in cycles]
    assert offsets[0][0] % p == 0
    for trial in range(8):
        targets = [
            [0 if trial == 0 else source.randrange(m) for _ in range(h)]
            for _ in range(2)
        ]
        values = []
        for target in targets:
            units = fit_three_moments(target, s, p, depth, source)
            xs = [0, 0, 0, 1]
            for z in units:
                xs.append(z * pow(xs[-1], -3, m) % m)
            assert len(xs) == b
            values.append(xs)
        X, Y = values
        C, D = offsets
        X[1] = (C[1] + 1) % m
        other = sum((X[j] - C[j]) * (Y[j] - D[j]) for j in range(b) if j != 1)
        Y[1] = (D[1] + b * grade - other) % m
        # Invert the full physical DFT independently of the tag construction.
        pairs = [
            (z, x)
            for cycle, values_at_cycle in zip(cycles, values, strict=True)
            for z, x in zip(cycle, values_at_cycle, strict=True)
        ]
        g = [
            pow(n, -1, m) * sum(value * pow(z, -j, m) for z, value in pairs) % m
            for j in range(n)
        ]
        f = [x - y for x, y in zip(g, c, strict=True)]
        physical_energy = sum(v * v for v in f)
        assert evaluate(f, omega, p) == 0 and physical_energy % m == grade
        W = phi(g)
        poly = orbit_polynomial(W, b)
        for cycle, wanted in zip(cycles, targets, strict=True):
            imag = pow(cycle[0], b, m)
            coefficients = [(a + imag * d) % m for a, d in reversed(poly)]
            assert coefficients[0] == 1
            for k in range(1, h + 1):
                predicted = -sum(coefficients[i] * wanted[k - i - 1] for i in range(k))
                assert (predicted - k * coefficients[k]) % m == 0
        expected = physical_energy + sum(x * x for x in c)
        expected += 2 * sum(x * y for x, y in zip(mask, f, strict=True))
        assert W[0] % 3 == expected % 3 and W[b] % 3 == 0
    assert all(pow(omega, j, p) for j in range(n))  # No native word at grade one.
    print("degree 32, prime, precision, local grade, joint Gaussian prefixes checked")
    print(p, depth, grade, 8)


if __name__ == "__main__":
    ternary_shape()
    split_prime_replay()
