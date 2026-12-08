"""Exact small replays for the polynomial Ritz search, using only Python integers."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import gcd, isqrt


# In the second replay d is the positive root of 125*d^2 - 3*d - 125.
# Represent a+b*d by the pair (a,b). A common positive factor in comparisons
# of two products can be discarded.
def scaled_product(u, v):
    a, b = u
    c, e = v
    return 125 * (a * c + b * e), 125 * (a * e + b * c) + 3 * b * e


def sign(value):
    return (value > 0) - (value < 0)


def field_sign(u):
    a, b = u
    c = 250 * a + 3 * b
    if b == 0 or sign(c) == sign(b) or c == 0:
        return sign(c) if b == 0 else sign(b)
    return sign(c) * sign(c * c - 62509 * b * b)


def compare_ratios(first, second):
    left = scaled_product(first[2:], second[:2])
    right = scaled_product(second[2:], first[:2])
    return field_sign((left[0] - right[0], left[1] - right[1]))


def check(shear):
    radius = 5
    side = range(-radius, radius + 1)
    masses = defaultdict(lambda: [0, 0, 0, 0])
    minimum, ties = None, 0
    gram = [[68, 65], [65, 64]] if shear else [[64, -63], [-63, 64]]
    other = [[64, -63], [-63, 64]]
    all_words = 0
    for word in product(side, repeat=4):
        x, y, z, w = word
        energy = (
            gram[0][0] * x * x + 2 * gram[0][1] * x * y + gram[1][1] * y * y
            + other[0][0] * z * z + 2 * other[0][1] * z * w + other[1][1] * w * w
        )
        all_words += 1
        if any(word):
            if minimum is None or energy < minimum:
                minimum, ties = energy, 0
            if energy == minimum:
                ties += 1

        # 125*p^2 for p=x-d*y; the rational replay uses p=x+y.
        u, v = (125 * (x * x + y * y), 3 * y * y - 250 * x * y) if shear else ((x + y) ** 2, 0)
        assert field_sign((u, v)) >= 0
        for length in range(5):
            entry = masses[word[:length]]
            entry[0] += u
            entry[1] += v
            entry[2] += energy * u
            entry[3] += energy * v

    prefix = ()
    for _ in range(4):
        best = None
        for value in sorted(side, key=lambda j: (abs(j), j)):
            child = prefix + (value,)
            if field_sign(masses[child][:2]) == 0:
                continue
            if best is None or compare_ratios(masses[child], masses[best]) < 0:
                best = child
        assert best is not None and compare_ratios(masses[best], masses[prefix]) <= 0
        prefix = best

    # At a fully specified word the conditional ratio equals its integer energy.
    final = masses[prefix]
    pivot = 0 if final[0] else 1
    assert final[pivot + 2] % final[pivot] == 0
    energy = final[pivot + 2] // final[pivot]
    assert (all_words, minimum, ties) == (14641, 2, 4)
    assert abs(prefix[0]) >= 2 and energy > minimum
    prim_energy = energy // gcd(*prefix) ** 2
    assert prim_energy == minimum
    print(f"changed basis={shear}, box={all_words}, minimum={minimum}, ties={ties}, "
          f"greedy word={prefix}, energy={energy}, after gcd={prim_energy}")


def check_separated_tracks(h):
    a, b = 8 * h, 4 * h
    radius = isqrt(b * b // (2 * b - 1))
    s = Fraction(radius * (radius + 1), 3)
    t = s * Fraction(3 * radius * (radius + 1) - 1, 5)
    coeff = a * (t - s * s) + 4 * (a - h) * s * s
    assert (t / s - 3 * s) * a + 2 * s * h < (t / s - 3 * s) * b + 2 * s

    def next_ratio(x):
        z = x * x
        return a * z + (a - 4 * (a - h)) * s + coeff / (z + s)

    # The derivative in z changes sign once. Test adjacent integer x, even when
    # the coordinate interval has exponentially many values in its bit length.
    lo, hi = 0, radius
    while lo < hi:
        mid = (lo + hi) // 2
        if a * (mid * mid + s) ** 2 >= coeff:
            hi = mid
        else:
            lo = mid + 1
    choices = {0, radius, lo, max(0, lo - 1)}
    x = min(choices, key=lambda v: (next_ratio(v), v))
    assert x > 0
    y0 = (a - h) * x // a
    def trap_cost(y):
        return h * (x * x + y * y) + (a - h) * (x - y) ** 2
    y = min((y0, min(radius, y0 + 1)), key=lambda v: (trap_cost(v), v))
    after_gcd = trap_cost(y) // gcd(x, y) ** 2
    retained = min(after_gcd, b)
    assert retained >= 2 * h
    print(f"four tracks h={h}, coordinate cap={radius}, first pair={(x, y)}, "
          f"retained energy={retained}, exact minimum=2")

    if h == 2:
        side = range(-radius, radius + 1)
        trap = [h * (i*i + j*j) + (a-h)*(i-j)**2 for i, j in product(side, repeat=2)]
        good = [i*i + j*j + (b-1)*(i-j)**2 for i, j in product(side, repeat=2)]
        count, ties, minimum = 0, 0, None
        for energies in product(trap, trap, good, good):
            val = sum(energies)
            count += 1
            if val == 0:
                continue
            if minimum is None or val < minimum:
                minimum, ties = val, 0
            ties += val == minimum
        assert (count, minimum, ties) == (390625, 2, 4)
        assert (x, y, retained) == (1, 1, 4)
        print(f"whole-box independent check: {count} words, {ties} signed minima")


def check_unary(parameter, swap):
    a = parameter
    A, B, C = a * a + 1, (2 * a + 1) ** 2 + 4, a * (2 * a + 1) + 2
    radius = isqrt(A * B)
    first, other = (B, A) if swap else (A, B)
    s = Fraction(radius * (radius + 1), 3)
    t = s * Fraction(3 * radius * (radius + 1) - 1, 5)
    rho = (t / s - s) * (first - other) / (2 * s * C)

    # Use Q(d), where d^2=1+rho*d and d>0, so no floating-point tie tests enter.
    def mul(left, right):
        u, v = left
        x, y = right
        return u * x + v * y, u * y + v * x + rho * v * y

    def field_difference_sign(left, right):
        u, v = left[0] - right[0], left[1] - right[1]
        z = 2 * u + rho * v
        if v == 0 or z == 0 or sign(z) == sign(v):
            return sign(z) if v == 0 else sign(v)
        return sign(z) * sign(z * z - v * v * (rho * rho + 4))

    def conditional(pin):
        z = pin * pin
        numerator = (first * z*z + (first + other) * s*z + other*t,
                     (first*rho - 4*C) * s*z + other*rho*t)
        denominator = z + s, rho * s
        return numerator, denominator

    lo, hi = 0, radius
    while lo < hi:
        mid = (lo + hi) // 2
        n0, v0 = conditional(mid)
        n1, v1 = conditional(mid + 1)
        if field_difference_sign(mul(n1, v0), mul(n0, v1)) >= 0:
            hi = mid
        else:
            lo = mid + 1
    pin = lo
    nearest = (-C * pin) // other
    partner = min((nearest, nearest + 1), key=lambda j: (abs(C * pin + other * j), abs(j)))
    assert pin > 0 and abs(partner) <= radius
    x, y = (partner, pin) if swap else (pin, partner)
    common = gcd(x, y)
    physical = ((a * x + (2 * a + 1) * y) // common, (x + 2 * y) // common)
    normalized = sum(j*j for j in physical)
    assert gcd(*physical) == 1
    print(f"unary a={a}, swap={swap}, written={(x,y)}, primitive physical={physical}, "
          f"retained energy={min(A, normalized)}, exact minimum=1")


if __name__ == "__main__":
    check(False)
    check(True)
    check_separated_tracks(2)
    check_separated_tracks(2**100)
    for parameter in (4, 16, 32, 64):
        for swap in (False, True):
            check_unary(parameter, swap)
