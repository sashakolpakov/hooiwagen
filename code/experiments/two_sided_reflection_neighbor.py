"""Check the systematic quaternary graphs of TWO_SIDED_REFLECTION_NEIGHBOR.md."""

from collections import Counter


EXPONENTS = (0, 1, 2, 3, 4, 6, 9)


def rotate(word, shift, n):
    return ((word << shift) | (word >> (n - shift))) & ((1 << n) - 1)


def binary_product(a, b, n):
    result = 0
    while b:
        bit = b & -b
        result ^= rotate(a, bit.bit_length() - 1, n)
        b -= bit
    return result


def binary_coefficients(a, n):
    return [(a >> j) & 1 for j in range(n)]


def negacyclic_product(a, b):
    n = len(a)
    result = [0] * n
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            if i + j < n:
                result[i + j] += x * y
            else:
                result[i + j - n] -= x * y
    return [x % 4 for x in result]


def quaternary_inverse(a):
    n = len(a)
    one = [1] + [0] * (n - 1)
    binary = sum((x % 2) << j for j, x in enumerate(a))
    assert binary.bit_count() % 2 == 1
    # In the binary truncated polynomial ring every unit has nth power one.
    power, exponent, result = binary, n - 1, 1
    while exponent:
        if exponent & 1:
            result = binary_product(result, power, n)
        power = binary_product(power, power, n)
        exponent >>= 1
    lifted = binary_coefficients(result, n)
    error = [(2 * u - v) % 4 for u, v in zip(one, negacyclic_product(lifted, a))]
    inverse = negacyclic_product(lifted, error)
    assert negacyclic_product(a, inverse) == one
    return inverse


def verify_seed():
    n = 16
    seed = sum(1 << i for i in EXPONENTS)
    weights = Counter(
        u.bit_count() + binary_product(u, seed, n).bit_count()
        for u in range(1 << n)
    )
    assert min(weight for weight in weights if weight) == 8
    assert all(weight % 4 == 0 for weight in weights)
    for j in range(1, n):
        expected = 6 if j in {1, 2, 3, 13, 14, 15} else 10
        assert (seed ^ rotate(seed, j, n)).bit_count() == expected
    print("Binary seed weight counts", dict(sorted(weights.items())))


def check_degree(n):
    k = n // 16
    shift = int(k != 1)
    slope = sum(1 << (shift + i * k) for i in EXPONENTS)
    flips = 1 ^ slope
    # First old track flips only at wrap; the chosen oriented axes have
    # positive first coordinate until wrap. Track differences swap + and -.
    minus = [0]
    for j in range(1, n):
        minus.append(minus[-1] ^ ((flips >> j) & 1))
    assert minus[-1] ^ (flips & 1) == minus[0]
    assert sum(minus) % 2 == (n - sum(minus)) % 2 == 1

    def tracks(w):
        # Old coordinates w/(2 sqrt(2)); return twice the projected axes.
        left, right = [], []
        for j, swap in enumerate(minus):
            u, v = w[j], w[n + j]
            if swap:
                v = -v
            assert (u + v) % 2 == (u - v) % 2 == 0
            left.append(((u + v) // 2) % 4)
            right.append(((u - v) // 2) % 4)
        return left, right

    left, right = tracks([1] * (2 * n))
    f = negacyclic_product(right, quaternary_inverse(left))
    conjugate = [f[0]] + [-x for x in reversed(f[1:])]
    assert negacyclic_product(f, conjugate) == [3] + [0] * (n - 1)
    assert sum(x * x for x in f) % 8 == 7

    def check_in_graph(w):
        u, v = tracks(w)
        assert negacyclic_product(u, f) == v

    # Integral lifts of a basis of the binary graph. Each row already has
    # coordinate sum eight. Add the generators of twice the even-sum lattice.
    for j in range(n):
        z = binary_coefficients(1 << j, n) + binary_coefficients(rotate(slope, j, n), n)
        assert sum(z) == 8
        check_in_graph([2 * value for value in z])
    for j in range(1, 2 * n):
        w = [0] * (2 * n)
        w[0], w[j] = -4, 4
        check_in_graph(w)
    check_in_graph([8] + [0] * (2 * n - 1))
    check_in_graph([1] * (2 * n))
    print(f"n={n}, checked {3*n+1} generators, half-coset minimum={n//4}, "
          f"quaternary slope={''.join(str(x) for x in f)}")


if __name__ == "__main__":
    verify_seed()
    for degree in (16, 32, 64, 128):
        check_degree(degree)
