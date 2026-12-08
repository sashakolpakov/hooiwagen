"""Finite exact controls for the modulus-6 and modulus-22 frame argument."""

from math import comb


def check_binary_seed():
    offsets = (0, 1, 2, 3, 4, 6, 9)
    rows = [sum(1 << ((i + k) % 16) for k in offsets) for i in range(16)]
    images = [0] * 65536
    minimum = 32
    for word in range(1, 65536):
        bit = word & -word
        images[word] = images[word ^ bit] ^ rows[bit.bit_length() - 1]
        weight = word.bit_count() + images[word].bit_count()
        assert weight % 4 == 0
        minimum = min(weight, minimum)
    assert minimum == 8
    return minimum


def check_prime_components(p):
    # Degree four, with r^2 + b*r - 1 = 0. Its reciprocal root
    # lies in the other irreducible factor of X^4+1.
    b = next(t for t in range(p) if t * t % p == (-2) % p)
    assert all((u * u + b * u - 1) % p for u in range(p))
    one, zero = (1, 0), (0, 0)

    def multiply(x, y):
        a, c = x
        e, f = y
        return ((a * e + c * f) % p, (a * f + c * e - b * c * f) % p)

    def power(x, k):
        value = one
        while k:
            if k & 1:
                value = multiply(value, x)
            x = multiply(x, x)
            k //= 2
        return value

    def negative(x):
        return tuple((-v) % p for v in x)

    r = (0, 1)
    assert power(r, 4) == negative(one)
    used = set()
    for a in range(p):
        for c in range(p):
            t = (a, c)
            if t == zero:
                continue
            inverse = power(t, p * p - 2)
            assert multiply(t, inverse) == one
            slope = (t, negative(inverse))
            assert multiply(*slope) == negative(one)
            for first in [(r, zero), (zero, power(r, 7)), (one, r)]:
                second = tuple(multiply(x, f) for x, f in zip(first, slope))
                word = (first, second)
                assert word not in used
                used.add(word)
    assert len(used) == 3 * (p * p - 1)
    return len(used)


def check_counting_margin(n, p):
    cap = (2 * p) ** 2
    bad = sum(comb(2 * n, j) * (p - 1) ** j for j in range(1, cap + 1))
    assert bad + 4 * n < p ** (n // 4) - 1
    return bad.bit_length(), (p ** (n // 4) - 1).bit_length()


def check_rational_similarity():
    # Columns of right multiplication by 1+4i+4S in the Hamilton basis.
    # Dividing by 3 must scale squared lengths by 11/3.
    columns = [(1, 4, 4, 0), (-4, 1, 0, 4), (-4, 0, 1, -4), (0, -4, 4, 1)]
    for i, x in enumerate(columns):
        for j, y in enumerate(columns):
            assert sum(a * b for a, b in zip(x, y)) == (33 if i == j else 0)
    assert (11 * pow(3, -1, 8)) % 8 == 1


if __name__ == "__main__":
    check_rational_similarity()
    print(f"binary seed: 65535 nonzero words, distance {check_binary_seed()}")
    for prime in (3, 11):
        words = check_prime_components(prime)
        bad_bits, pool_bits = check_counting_margin(8192, prime)
        print(f"p={prime}: {words} small CRT words pin unique slopes; at n=8192, "
              f"bad-distance bound has {bad_bits} bits, mixed pool has {pool_bits} bits")
