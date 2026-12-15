"""Construct and verify minimum vectors in prime Craig difference lattices."""

from itertools import combinations
from math import comb, isqrt


def is_prime(p):
    return p >= 2 and all(p % t for t in range(2, isqrt(p) + 1))


def split_coset_witness(p, degree, width):
    """Use two unions of width fibres of x -> x**degree in F_p^*."""
    assert is_prime(p) and (p - 1) % degree == 0
    order = (p - 1) // degree
    assert comb(order, width) > p ** (width - 1)
    fibres = {}
    for x in range(1, p):
        fibres.setdefault(pow(x, degree, p), []).append(x)
    assert all(len(block) == degree for block in fibres.values())
    moments = {y: tuple(pow(y, j, p) for j in range(1, width)) for y in fibres}
    seen = {}
    for trials, values in enumerate(combinations(sorted(fibres), width), 1):
        key = tuple(sum(entries) % p for entries in zip(*(moments[y] for y in values)))
        if key in seen:
            first = sorted(x for y in seen[key] for x in fibres[y])
            second = sorted(x for y in values for x in fibres[y])
            return first, second, trials
        seen[key] = values
    raise AssertionError("more inputs than syndromes")


def dickson_witness(p, k):
    """Scan the fibres of the monic Dickson polynomial D_k(X,a)."""
    assert is_prime(p) and (p + 1) % k == 0 and (p + 1) // k >= 4
    a = next(x for x in range(1, p) if pow(x, (p - 1) // 2, p) == p - 1)
    fibres = {}
    for x in range(p):
        previous, value = 2, x
        for _ in range(2, k + 1):
            previous, value = value, (x * value - a * previous) % p
        fibres.setdefault(value, []).append(x)
    full = [points for _, points in sorted(fibres.items()) if len(points) == k]
    assert len(full) >= (p + 1) // k // 2
    return full[0], full[1], len(full)


def check_witness(p, k, positive, negative):
    assert 1 <= k <= (p - 1) // 2
    assert len(set(positive) | set(negative)) == 2 * k
    assert len(positive) == len(negative) == k
    word = [0] * p
    for x in positive:
        word[x] = 1
    for x in negative:
        word[x] = -1
    assert sum(word) == 0 and sum(c * c for c in word) == 2 * k
    # Binomial coefficients are the coefficients of f(1+T). Vanishing mod p
    # through degree k-1 tests the original Craig congruences independently.
    for j in range(1, k):
        assert sum(c * comb(x, j) for x, c in enumerate(word) if c and x >= j) % p == 0


def signed_affine_orbit(p, positive, negative):
    words = set()
    for slope in range(1, p):
        for intercept in range(p):
            plus = tuple(sorted((slope * x + intercept) % p for x in positive))
            minus = tuple(sorted((slope * x + intercept) % p for x in negative))
            words.update(((plus, minus), (minus, plus)))
    return words


if __name__ == "__main__":
    for p, d, t in [(233, 8, 2), (593, 16, 2), (461, 4, 3)]:
        k = d * t
        assert (p - 1) % k and (p + 1) % k
        first, second, trials = split_coset_witness(p, d, t)
        check_witness(p, k, first, second)
        print(f"split p={p} k={k} d={d} t={t} subsets_tested={trials} norm2={2*k}")
    for p, k in [(19, 5), (29, 6), (149, 30), (1009, 202)]:
        first, second, count = dickson_witness(p, k)
        check_witness(p, k, first, second)
        print(f"nonsplit p={p} k={k} full_fibres={count} norm2={2*k}")
        if p <= 29:
            words = signed_affine_orbit(p, first, second)
            assert count == 2 and len(words) >= p * (p - 1) * count * (count - 1) // 2
            for plus, minus in words:
                check_witness(p, k, plus, minus)
            print(f"p={p} distinct_signed_affine_words={len(words)}")

    # Delete 4 from a full fibre of D_4(X,1) over F_19.
    p = 19
    values = [(x**3 + 4*x*x + 12*x + 10) % p for x in range(p)]
    for x, value in enumerate(values):
        assert ((x - 4) * value - (x**4 - 4*x*x - 2)) % p == 0
    assert values[4] == (4 * 4**3 - 8 * 4) % p
    first = [x for x, value in enumerate(values) if value == 0]
    second = [x for x, value in enumerate(values) if value == 10]
    assert first == [8, 11, 15] and second == [0, 5, 10]
    check_witness(p, 3, first, second)
    print("secant p=19 k=3 center=4 norm2=6")
