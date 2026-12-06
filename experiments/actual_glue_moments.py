"""Finite exact replay of the three-register physical-moment construction."""

from functools import reduce
from itertools import product
from math import comb, gcd, isqrt

# Physical coordinates (a0,a1,b0,b1) encode a(X²)+X b(X²), omega=2 mod 17.
# Both pure bases have columns (4,-1),(5,3), with off-diagonal Gram entry 17.
# Their product with 2I-J has columns (3,-5),(14,5), determinant 85.
P, OMEGA, PERIOD, BUDGET = 17, 2, 5, 5
FULL = (range(P), range(PERIOD), range(PERIOD))


def child(g, nuisance, shared_lift):
    a = shared_lift * g + 4 * nuisance
    b = -nuisance
    w0 = (5 * a - 14 * b + 42) // 85
    w1 = (5 * a + 3 * b + 42) // 85
    return (a - 3 * w0 - 14 * w1, b + 5 * w0 - 5 * w1)


def word(t):
    g, left, right = t
    return child(g, left, 35) + child(g, right, 280)


def energy(x):
    return sum(c * c for c in x)


def labels(x):
    a, b, c, d = x
    return (a + 4 * b) % P, (-OMEGA * (c + 4 * d)) % P


def child_moments(g, nuisance, lift, powers, order):
    totals = [0] * (order + 1)
    for j in nuisance:
        x, y = child(g, j, lift)
        term = x ** powers[0] * y ** powers[1]
        cost = x * x + y * y
        for degree in range(order + 1):
            totals[degree] += term
            term *= cost
    return totals


def joint_moments(box, order, powers=(0, 0, 0, 0), window=None):
    """Sum physical monomial times energy powers; exclude the zero word."""
    totals = [0] * (order + 1)
    for g in box[0]:
        if window:
            u, v, lo, hi = window
            if not lo <= (u * g + v) % P <= hi:
                continue
        left = child_moments(g, box[1], 35, powers[:2], order)
        right = child_moments(g, box[2], 280, powers[2:], order)
        for d in range(order + 1):
            totals[d] += sum(comb(d, j) * left[j] * right[d - j] for j in range(d + 1))
        if g == 0 and 0 in box[1] and 0 in box[2] and not any(powers):
            totals[0] -= 1
    return totals


def inner(left, right, moments):
    return sum(
        x * y * moments[i + j] for i, x in enumerate(left) for j, y in enumerate(right)
    )


def signed_moments(moments, e):
    return [
        (1 - e * e) * moments[i] + 2 * e * moments[i + 1] - moments[i + 2]
        for i in range(len(moments) - 2)
    ]


def discover(moments, e, cap):
    """Seek a positive polynomial using only the signed moment Gram."""
    signed = signed_moments(moments, e)
    orthogonal = []
    for d in range(cap + 1):
        poly = [0] * d + [1]
        for other, norm in orthogonal:
            cross = inner(poly, other, signed)
            poly = [
                norm * c - (cross * other[i] if i < len(other) else 0)
                for i, c in enumerate(poly)
            ]
            content = reduce(gcd, poly)
            poly = [c // content for c in poly]
        norm = inner(poly, poly, signed)
        if norm > 0:
            return poly
        if norm == 0:
            return None  # This finite search abstains at a singular pivot.
        orthogonal.append((poly, norm))
    return None


def read_witness(e, poly):
    def price(box):
        moments = joint_moments(box, 2 * len(poly))
        return inner(poly, poly, signed_moments(moments, e))

    box = list(FULL)
    current = price(box)
    assert current > 0
    for i in range(3):
        while len(box[i]) > 1:
            whole = box[i]
            half = len(whole) // 2
            box[i] = whole[:half]
            left = price(box)
            if left > 0:
                current = left
            else:
                box[i] = whole[half:]
                current -= left
                assert current > 0
    key = tuple(r.start for r in box)
    x = word(key)
    assert energy(x) == e and labels(x) == (key[0], key[0])
    return key, x


def main():
    # U' inverse rows are (5,-14)/85 and (5,3)/85; four times the
    # physical energy cap times both squared row norms is strictly below 1.
    assert 4 * BUDGET * max(5**2 + 14**2, 5**2 + 3**2) < 85**2
    triples = list(product(*FULL))
    words = [word(t) for t in triples]
    assert len(set(words)) == len(triples)
    assert all(labels(x) == (t[0], t[0]) for t, x in zip(triples, words))

    radius = isqrt(BUDGET)
    direct = {
        x
        for x in product(range(-radius, radius + 1), repeat=4)
        if energy(x) <= BUDGET and labels(x)[0] == labels(x)[1]
    }
    assert direct == {x for x in words if energy(x) <= BUDGET}
    minimum = min(energy(x) for x in direct if any(x))
    shell_size = sum(energy(x) == minimum for x in direct)
    print(
        f"{len(triples)} distinct native triples; direct squared minimum {minimum}, {shell_size} words"
    )

    queries = 0
    for box in (FULL, (range(3, 15), range(1, 4), range(2))):
        for window in (None, (7, 2, 2, 8)):
            for powers in ((0, 0, 0, 0), (1, 0, 0, 1), (0, 2, 1, 0)):
                expected = [0] * 5
                for t in product(*box):
                    x = word(t)
                    if not any(x):
                        continue
                    if (
                        window
                        and not window[2]
                        <= (window[0] * t[0] + window[1]) % P
                        <= window[3]
                    ):
                        continue
                    value = 1
                    for coordinate, exponent in zip(x, powers):
                        value *= coordinate**exponent
                    for j in range(5):
                        expected[j] += value * energy(x) ** j
                assert joint_moments(box, 4, powers, window) == expected
                queries += len(expected)
    print(f"{queries} windowed mixed moments matched direct enumeration")

    degree_cap = 12
    moments = joint_moments(FULL, 2 * degree_cap + 2)
    for e in range(1, BUDGET + 1):
        poly = discover(moments, e, degree_cap)
        if poly is not None:
            key, x = read_witness(e, poly)
            assert e == minimum
            print(
                f"first positive guard e={e}, polynomial degree {len(poly) - 1}, key {key}, word {x}"
            )
            break
    else:
        raise AssertionError("no positive guard found")


if __name__ == "__main__":
    main()
