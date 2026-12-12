"""Exact stationary-phase checks in GR(3^t,1) and GR(3^t,2), through t=4.

Ring elements are (a,0) in degree one and a+b*i, i^2=-1, in degree two.
kloosterman_terms returns a sparse integer combination of powers of a
primitive 3^t-th complex root. reduce_terms makes this representation unique.
The literal unit loop is confined to the independent audit and the t=1 base.
"""

from collections import Counter
from functools import cache
from itertools import product
from random import Random


def mul(x, y, modulus):
    return (
        (x[0] * y[0] - x[1] * y[1]) % modulus,
        (x[0] * y[1] + x[1] * y[0]) % modulus,
    )


def scale(k, x, modulus):
    return (k * x[0] % modulus, k * x[1] % modulus)


def inverse(x, modulus):
    unit = pow((x[0] ** 2 + x[1] ** 2) % modulus, -1, modulus)
    return (unit * x[0] % modulus, -unit * x[1] % modulus)


def elements(degree, modulus):
    if degree not in (1, 2):
        raise ValueError("This replay supports residue degrees one and two")
    return product(range(modulus), range(modulus if degree == 2 else 1))


def canonical_pair(degree, x, modulus):
    if degree not in (1, 2) or degree == 1 and x[1] % modulus:
        raise ValueError("Element does not belong to the replay ring")
    return scale(1, x, modulus)


def ord3(x, t):
    a, b = x
    for s in range(t):
        if a % 3 or b % 3:
            return s
        a //= 3
        b //= 3
    return t


def field_kloosterman(degree, a, c):
    terms = Counter()
    for u in elements(degree, 3):
        if u != (0, 0):
            exponent = degree * (mul(a, u, 3)[0] + mul(c, inverse(u, 3), 3)[0]) % 3
            terms[exponent] += 1
    return terms


def field_sqrt_sign(degree, y):
    # For F9 the quadratic character is the F3* value of the norm.
    norm = (y[0] if degree == 1 else y[0] ** 2 + y[1] ** 2) % 3
    assert norm in (1, 2)
    return 1 if norm == 1 else -1


def hensel_roots(degree, m, a, c):
    modulus = 3**m
    roots = []
    for r in elements(degree, 3):
        if mul(a, mul(r, r, 3), 3) != scale(1, c, 3):
            continue
        # Newton doubling at a unit derivative; all arithmetic at final precision.
        correct_digits = 1
        while correct_digits < m:
            product_at_r = mul(a, mul(r, r, modulus), modulus)
            error = (
                (product_at_r[0] - c[0]) % modulus,
                (product_at_r[1] - c[1]) % modulus,
            )
            inv_derivative = inverse(scale(2, mul(a, r, modulus), modulus), modulus)
            delta = mul(error, inv_derivative, modulus)
            r = ((r[0] - delta[0]) % modulus, (r[1] - delta[1]) % modulus)
            correct_digits *= 2
        assert mul(a, mul(r, r, modulus), modulus) == c
        roots.append(r)
    assert len(roots) in (0, 2)
    return roots


def kloosterman_terms(degree, t, a, b, h=(1, 0)):
    modulus = 3**t
    if t < 1:
        raise ValueError("Precision must be positive")
    a, b, h = [canonical_pair(degree, x, modulus) for x in (a, b, h)]
    if ord3(h, t):
        raise ValueError("h must be a unit")
    c = mul(b, h, modulus)
    size = 3**degree
    s = min(ord3(a, t), ord3(c, t))
    if s == t:
        return Counter({0: (size - 1) * size ** (t - 1)})
    shift = 3**s
    a = (a[0] // shift, a[1] // shift)
    c = (c[0] // shift, c[1] // shift)
    m = t - s
    if m == 1:
        return Counter(
            {shift * e: size**s * w for e, w in field_kloosterman(degree, a, c).items()}
        )
    if ord3(a, m) or ord3(c, m):
        return Counter()
    output = Counter()
    for r in hensel_roots(degree, m, a, c):
        # Stationary value Au+C/u=2Ar; quadratic coefficient C/r^3=A/r.
        phase = shift * 2 * degree * mul(a, r, 3**m)[0] % modulus
        amplitude = size ** (s + m // 2)
        if m % 2 == 0:
            output[phase] += amplitude
        else:
            sign = field_sqrt_sign(degree, mul(a, inverse(r, 3), 3))
            if degree == 1:
                # Canonical field Gauss sum is 1 + 2*zeta_3.
                output[phase] += amplitude * sign
                output[(phase + modulus // 3) % modulus] += 2 * amplitude * sign
            else:
                # Tr((a+bi)^2)=2(a^2-b^2): the two F3 Gauss factors
                # have opposite phases, with product exactly 3.
                output[phase] += 3 * amplitude * sign
    return output


def reduce_terms(terms, t):
    # Phi_(3^t)(X) = 1 + X^step + X^(2*step).
    modulus = 3**t
    step = modulus // 3
    counts = [0] * modulus
    for e, v in terms.items():
        counts[e % modulus] += v
    return tuple(counts[i] - counts[2 * step + i % step] for i in range(2 * step))


@cache
def unit_table(degree, t):
    modulus = 3**t
    rows = []
    for u, v in elements(degree, modulus):
        if u % 3 or v % 3:
            d = pow((u * u + v * v) % modulus, -1, modulus)
            rows.append((u, v, u * d % modulus, -v * d % modulus))
    return rows


def literal_kloosterman(degree, t, a, b, h):
    # Expand real coordinates directly, independently of the stationary formula.
    modulus = 3**t
    cr = b[0] * h[0] - b[1] * h[1]
    ci = b[0] * h[1] + b[1] * h[0]
    hist = Counter(
        degree * (a[0] * u - a[1] * v + cr * iu - ci * iv) % modulus
        for u, v, iu, iv in unit_table(degree, t)
    )
    return reduce_terms(hist, t)


def sample_valuation(rng, order, precision):
    if order == precision:
        return (0, 0)
    modulus = 3**precision
    while True:
        unit = rng.randrange(modulus), rng.randrange(modulus)
        if unit[0] % 3 or unit[1] % 3:
            return scale(3**order, unit, modulus)


def check_coefficients():
    rng = Random(973)
    total = 0
    for degree in (1, 2):
        for t in (1, 2, 3, 4):
            modulus = 3**t
            h = (2 % modulus, 1 if degree == 2 else 0)
            if degree == 1 or t <= 2:
                cases = product(elements(degree, modulus), repeat=2)
            else:
                cases = [
                    (sample_valuation(rng, i, t), sample_valuation(rng, j, t))
                    for i, j in product(range(t + 1), repeat=2)
                    for _ in range(4)
                ]
            count = 0
            for a, b in cases:
                fast = reduce_terms(kloosterman_terms(degree, t, a, b, h), t)
                assert fast == literal_kloosterman(degree, t, a, b, h), (
                    degree,
                    t,
                    a,
                    b,
                    h,
                    fast,
                )
                count += 1
            total += count
            print(
                "degree, precision, units, exact coefficient comparisons",
                degree,
                t,
                len(unit_table(degree, t)),
                count,
            )
    return total


def check_inverse_graph(t):
    """Recover named pair-of-trace bins by Fourier inversion using fast sums."""
    degree = 2
    modulus = 3**t
    a, b, h = (1, 2), (2, 1), (2, 1)
    c = mul(b, h, modulus)
    actual = Counter()
    for u, v, iu, iv in unit_table(degree, t):
        x = degree * (a[0] * u - a[1] * v) % modulus
        y = degree * (c[0] * iu - c[1] * iv) % modulus
        actual[x, y] += 1
    spectrum = [
        (
            j,
            k,
            kloosterman_terms(degree, t, scale(j, a, modulus), scale(k, b, modulus), h),
        )
        for j, k in product(range(modulus), repeat=2)
    ]
    if t <= 2:
        targets = list(product(range(modulus), repeat=2))
    else:
        populated = next(iter(actual))
        empty = next(
            pair for pair in product(range(modulus), repeat=2) if pair not in actual
        )
        targets = sorted({(0, 0), populated, empty, (1, 1), (2, 4)})
    has_empty = has_positive = False
    for x, y in targets:
        terms = Counter()
        for j, k, kloosterman in spectrum:
            for e, w in kloosterman.items():
                terms[(e - j * x - k * y) % modulus] += w
        coeffs = reduce_terms(terms, t)
        assert coeffs[0] == actual[x, y] * modulus**2 and not any(coeffs[1:])
        has_empty |= actual[x, y] == 0
        has_positive |= actual[x, y] > 0
    assert has_empty and has_positive
    print(
        "inverse graph precision, priced bins, total/nonempty bins",
        t,
        len(targets),
        modulus**2,
        len(actual),
    )
    return len(targets)


if __name__ == "__main__":
    total = check_coefficients()
    bins = sum(check_inverse_graph(t) for t in (1, 2, 3, 4))
    print("Verified exact sums and inverse-graph bins", total, bins)
