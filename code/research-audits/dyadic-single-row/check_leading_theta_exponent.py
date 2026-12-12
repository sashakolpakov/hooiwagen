"""Check graph equality and first-grade recovery with exact integer arithmetic."""

from math import isqrt
from sympy import Matrix, eye, kronecker_product, zeros


def ball(dimension, budget):
    if dimension == 0:
        yield ()
        return
    bound = isqrt(budget)
    for coordinate in range(-bound, bound + 1):
        for suffix in ball(dimension - 1, budget - coordinate**2):
            yield (coordinate,) + suffix


def check(n, coefficients, q, s):
    m = len(coefficients) + 1
    d = n * m
    j = zeros(n)
    for i in range(n - 1):
        j[i + 1, i] = 1
    j[0, n - 1] = -1
    h = Matrix.hstack(*[sum((a * j**i for i, a in enumerate(poly)), zeros(n))
                         for poly in coefficients])
    basis = eye(d)
    basis[-n:, :-n] = h
    basis[-n:, -n:] = q * eye(n)

    c = eye(m)
    c[-1, :-1] = Matrix.ones(1, m - 1)
    upper = zeros(m)
    for i in range(m - 1):
        upper[i, i + 1] = 1
    small = c * (s * eye(m) + upper) * (s * eye(m) + upper.T) * c.inv()
    transform = kronecker_product(small, eye(n))
    new_basis = transform * basis
    new_q = q * s ** (2 * m)
    assert new_basis.det() == new_q**n

    pivot = new_basis[:-n, :-n]
    assert (pivot - eye(d - n)).applyfunc(lambda x: x % 2).is_zero_matrix
    inverse = eye(d - n)
    precision = 2
    while precision < new_q:
        precision = min(precision**2, new_q)
        inverse = (inverse * (2 * eye(d - n) - pivot * inverse)) % precision
    new_h = (new_basis[-n:, :-n] * inverse) % new_q
    assert ((new_h * new_basis[:-n, :] - new_basis[-n:, :]) % new_q).is_zero_matrix
    assert ((new_h - h) % 2).is_zero_matrix
    assert j * new_h % new_q == new_h * kronecker_product(eye(m - 1), j) % new_q

    members = []
    for word in ball(d, 4):
        if not any(word):
            continue
        v = Matrix(word)
        if ((h * v[:-n, :] - v[-n:, :]) % q).is_zero_matrix:
            image = transform * v
            members.append((int(v.dot(v)), int(image.dot(image))))
    source_min = min(a for a, _ in members)
    image_min = min(b for _, b in members)
    # Every omitted source word has grade at least five. The singular-value
    # bound certifies that all those images lie above the measured minimum.
    assert (s - 6 * m) ** 2 * s**2 * 5 > image_min
    for error in (-6 * d, 0, 6 * d):
        assert (image_min + error + s**4 // 2) // s**4 == source_min
    return source_min, len(members)


if __name__ == "__main__":
    fixtures = [
        (4, [(1, 0, 0, 0)], 16),
        (4, [(9, 8, 8, 8)], 16),
        (2, [(1, 0), (1, 2)], 8),
        (2, [(1, 2), (3, 0), (1, 0)], 4),
    ]
    for n, h, q in fixtures:
        for scale_bits in (20, 50):
            mu, count = check(n, h, q, 2**scale_bits)
            print(f"n={n} tracks={len(h)+1} Q={q} log2(s)={scale_bits} "
                  f"source_min={mu} nonzero_words_through_4={count}")
