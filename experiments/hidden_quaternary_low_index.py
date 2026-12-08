"""Finite checks of two dyadic low-index graph restrictions in degree 16."""
from math import gcd


def product4(a, b):
    n = len(a)
    c = [0] * n
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            sign = 1 if i + j < n else -1
            c[(i + j) % n] += sign * x * y
    return [x % 4 for x in c]


def plus(a, b):
    return [(x + y) % 4 for x, y in zip(a, b)]


def conj(a):
    return [a[0]] + [(-x) % 4 for x in reversed(a[1:])]


def power(a, k):
    ans = [1] + [0] * (len(a) - 1)
    while k:
        if k & 1:
            ans = product4(ans, a)
        a = product4(a, a)
        k //= 2
    return ans


def binary_mask(a):
    return sum((x % 2) << i for i, x in enumerate(a))


def binary_valuation(mask, n):
    value = 0
    while mask and not mask.bit_count() % 2:
        quotient = 0
        for i in reversed(range(1, mask.bit_length())):
            if mask & (1 << i):
                mask ^= 3 << (i - 1)
                quotient |= 1 << (i - 1)
        assert mask == 0
        mask = quotient
        value += 1
    return value if mask else n


def binary_kernel_index(multiplier, n):
    """Count the full image by independent XOR enumeration of all binary words."""
    values = {0}
    limit = (1 << n) - 1
    for j in range(n):
        col = ((multiplier << j) | (multiplier >> (n - j))) & limit
        values.update(x ^ col for x in tuple(values))
    return len(values)


def fixed_count(odd):
    """Count the full mod-four multiplier kernel, keeping its even part separately."""
    m = len(odd)
    zero = (0,) * m
    counts = [0, 0]
    cols = [tuple(product4(odd, [int(k == j) for k in range(m)])) for j in range(m)]

    def step(j, total, even):
        if j == m:
            if total == zero:
                counts[0] += 1
                counts[1] += even
            return
        for digit in range(4):
            step(j + 1, total, even and not digit % 2)
            total = tuple((v + c) % 4 for v, c in zip(total, cols[j]))

    step(0, zero, True)
    return tuple(counts)


def generators(n):
    m = n // 2
    one = [1] + [0] * (n - 1)
    X = [0, 1] + [0] * (n - 2)
    Y = product4(X, X)
    a = [0] * n
    for i, v in enumerate([1, 1, -1, 2]):
        a[i * (n // 4)] = v % 4

    h = product4(a, plus(one, conj(Y)))
    even = plus(a, [(2 * z) % 4 for z in product4(X, h)])
    yield "even", even

    for name, tail in (("connected", power(plus(one, Y), m - 2)),
                       ("sparse", plus(one, power(X, m)))):
        U = plus(one, product4(X, tail))
        conjugate_inverse = power(conj(U), 2 * n - 1)
        assert product4(conj(U), conjugate_inverse) == one
        yield name, product4(a, product4(U, conjugate_inverse))


def main():
    n = 16
    m = n // 2
    for name, f in generators(n):
        assert product4(f, conj(f)) == [3] + [0] * (n - 1)
        assert sum(v * v for v in f) % 8 == 7
        supp = [i for i, v in enumerate(f) if v % 2]
        stride = n
        for i in supp:
            stride = gcd(stride, i - supp[0])
        odd = f[1::2]
        k = m - binary_valuation(binary_mask(odd), m)
        parent = binary_kernel_index(binary_mask([v if i % 2 else 0 for i, v in enumerate(f)]), n)
        assert parent == 2 ** (2 * k)
        total, even = fixed_count(odd)
        if name == "even":
            assert total == 2 * even == 512
        else:
            assert stride == 1 and total == even == 2 ** (m - k)
            assert k == (1 if name == "connected" else m // 2 - 1)
        print(f"{name}: binary weight {len(supp)}, stride {stride}, "
              f"parent intersection index {parent}, fixed first words {total}, even {even}")


if __name__ == "__main__":
    main()
