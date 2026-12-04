"""A singular, high-precision resultant window through the inert Gaussian prime.

The polynomial suppliers use one fixture word each. The search receives an
ordinary Gaussian polynomial, a valuation threshold, the native row and a cap.
It has no seed word. All bounded words are enumerated separately for comparison.
"""

from itertools import product
from math import comb, isqrt

from dyadic_quartic_inverse import multiply as physical_multiply
from dyadic_quartic_inverse import phi

ELL = 5
CAP = 25
P = 17
OMEGA = 2
ONE = (1, 0)
ZERO = (0, 0)
DIGITS = tuple(product(range(ELL), repeat=2))


def gaussian_product(x, y):
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c)


def gaussian_sum(x, y):
    return (x[0] + y[0], x[1] + y[1])


def gaussian_i_mod(precision):
    """The Gaussian i under the embedding at lambda=2+i, with i=-2 mod 5."""
    root, modulus = 3, ELL
    for _ in range(1, precision):
        residue = (root * root + 1) // modulus
        root += modulus * (-residue * pow(2 * root, -1, ELL) % ELL)
        modulus *= ELL
    assert (root * root + 1) % modulus == 0
    return root


def make_window(seed, depth):
    # For u=a+bX, P(T)=T²-2aT+a²-i b². Its shift shares all roots mod lambda.
    w = phi(seed)
    a, b = w[::2], w[1::2]
    a2, b2 = gaussian_product(a, a), gaussian_product(b, b)
    polynomial = ((a2[0] + b2[1], a2[1] - b2[0]), (-2 * a[0], -2 * a[1]), ONE)
    constant, linear, _ = polynomial
    shifted = (
        gaussian_sum(constant, (ELL**2 - ELL * linear[0], -ELL * linear[1])),
        (linear[0] - 2 * ELL, linear[1]),
        ONE,
    )
    g = [ZERO] * 5
    for j, left in enumerate(polynomial):
        for k, right in enumerate(shifted):
            g[j + k] = gaussian_sum(g[j + k], gaussian_product(left, right))
    score = depth * (len(g) - 1)
    g[0] = gaussian_sum(g[0], (ELL**score, 0))
    return g, score


class LocalRing:
    """(Z/5^h)[X]/(X²-i) with Frobenius X -> -X."""

    def __init__(self, precision):
        self.precision = precision
        self.modulus = ELL**precision
        self.i = gaussian_i_mod(precision)

    def product(self, x, y):
        a, b = x
        c, d = y
        m = self.modulus
        return ((a * c + self.i * b * d) % m, (a * d + b * c) % m)

    def add(self, x, y):
        return ((x[0] + y[0]) % self.modulus, (x[1] + y[1]) % self.modulus)

    def scale(self, x, k):
        return (k * x[0] % self.modulus, k * x[1] % self.modulus)

    def project(self, word):
        a, b, c, d = word
        return ((a + self.i * c) % self.modulus, (b + self.i * d) % self.modulus)

    def gaussian(self, z):
        return ((z[0] + self.i * z[1]) % self.modulus, 0)

    def inverse(self, x):
        a, b = x
        inverse_norm = pow((a * a - self.i * b * b) % self.modulus, -1, self.modulus)
        return self.scale((a, -b), inverse_norm)

    def tag(self, x):
        square = self.product(x, x)
        product_with_conjugate = self.product(x, (x[0], -x[1]))
        return self.product(square, product_with_conjugate)

    def evaluate(self, coefficients, x):
        value = ZERO
        for c in reversed(coefficients):
            value = self.add(self.product(value, x), c)
        return value


def valuation(x, cap):
    value = 0
    while value < cap and x[0] % ELL == 0 and x[1] % ELL == 0:
        x = (x[0] // ELL, x[1] // ELL)
        value += 1
    return value


def root_disks(g, depth):
    degree = len(g) - 1
    ring = LocalRing(degree * depth + 1)
    residue = LocalRing(1)
    coefficients = [ring.gaussian(z) for z in g]
    layer, widths, largest_content = [ZERO], [], 0
    singular_branches = 0
    for j in range(depth):
        next_layer = []
        for a in layer:
            powers = [ONE]
            for _ in range(degree):
                powers.append(ring.product(powers[-1], a))
            # Coefficients of G(a+5^j T), before removing the common content.
            translated = []
            for r in range(degree + 1):
                total = ZERO
                for h in range(r, degree + 1):
                    term = ring.product(coefficients[h], powers[h - r])
                    total = ring.add(total, ring.scale(term, comb(h, r)))
                translated.append(ring.scale(total, ELL ** (j * r)))
            content = min(valuation(c, ring.precision) for c in translated)
            assert content <= j * degree
            largest_content = max(largest_content, content)
            reduced = [
                (a0 // ELL**content % ELL, a1 // ELL**content % ELL)
                for a0, a1 in translated
            ]
            derivative = [residue.scale(reduced[h], h) for h in range(1, degree + 1)]
            for digit in DIGITS:
                if residue.evaluate(reduced, digit) != ZERO:
                    continue
                singular_branches += residue.evaluate(derivative, digit) == ZERO
                next_layer.append((a[0] + ELL**j * digit[0], a[1] + ELL**j * digit[1]))
        layer = next_layer
        widths.append(len(layer))
        assert len(layer) <= degree
    return layer, widths, singular_branches, largest_content


def unit_lifts(target, length):
    residue = LocalRing(1)
    x0 = (target[0] % ELL, target[1] % ELL)
    roots = [x for x in DIGITS if x != ZERO and residue.tag(x) == x0]
    steps = 0
    for j in range(1, length):
        ring = LocalRing(j + 1)
        place = ELL**j
        lifted = []
        for x in roots:
            # x'=x(1+5^j z). The linearized map (3+Frob) has diagonal (4,2).
            correction = ring.product(target, ring.inverse(ring.tag(x)))
            assert (correction[0] - 1) % place == 0 and correction[1] % place == 0
            z0 = ((correction[0] - 1) // place) * pow(4, -1, ELL) % ELL
            z1 = (correction[1] // place) * pow(2, -1, ELL) % ELL
            lifted_x = ring.product(x, (1 + place * z0, place * z1))
            assert ring.tag(lifted_x) == ring.scale(target, 1)
            lifted.append(lifted_x)
            steps += 1
        roots = lifted
    return roots, steps


def gaussian_center(integer, t):
    # Gaussian nearest plane in the square lattice (2+i)^t Z[i].
    divisor = ONE
    for _ in range(t):
        divisor = gaussian_product(divisor, (2, 1))
    u, v = divisor
    norm = ELL**t
    assert u * u + v * v == norm
    q = (
        (2 * integer * u + norm) // (2 * norm),
        (-2 * integer * v + norm) // (2 * norm),
    )
    x, y = gaussian_product(divisor, q)
    return (integer - x, -y)


def is_native(word):
    return sum(z * OMEGA**j for j, z in enumerate(word)) % P == 0


def passes(g, score, ring, word):
    coefficients = [ring.gaussian(z) for z in g]
    x = ring.project(word)
    return valuation(ring.evaluate(coefficients, ring.tag(x)), score) == score


def resultant(g, ring, word):
    """Compute Res(P_f,G) by Gaussian polynomial remainders, without evaluating G at W."""
    w = phi(word)
    a, b = (ring.gaussian(x)[0] for x in (w[::2], w[1::2]))
    p0, p1 = (a * a - ring.i * b * b) % ring.modulus, -2 * a % ring.modulus
    raw = [ring.gaussian(coefficient)[0] for coefficient in g]
    while len(raw) > 2:
        leading = raw.pop()
        raw[-1] = (raw[-1] - leading * p1) % ring.modulus
        raw[-2] = (raw[-2] - leading * p0) % ring.modulus
    c0, c1 = raw
    return (c0 * c0 - p1 * c0 * c1 + p0 * c1 * c1) % ring.modulus


def select(g, score, t, units_only):
    s = t if units_only else 4 * t
    roots, widths, singular, content = root_disks(g, s)
    assert score > content
    ring = LocalRing(score + 1)
    target = LocalRing(t)
    selected = set()
    lifts = 0
    for w in roots:
        wval = valuation(w, s)
        if wval == s or wval % 4:
            continue
        v = wval // 4
        if v >= t or (units_only and v):
            continue
        assert s - 4 * v >= t - v
        units, calls = unit_lifts(
            (w[0] // ELL ** (4 * v), w[1] // ELL ** (4 * v)), t - v
        )
        lifts += calls
        for u in units:
            c = target.scale(u, ELL**v)
            real, imag = gaussian_center(c[0], t), gaussian_center(c[1], t)
            word = (real[0], imag[0], real[1], imag[1])
            assert target.project(word) == c
            if (
                0 < sum(z * z for z in word) <= CAP
                and is_native(word)
                and passes(g, score, ring, word)
            ):
                selected.add(word)
    return selected, widths, singular, content, lifts


def main():
    t = 1
    while ELL**t <= 4 * CAP:
        t += 1
    assert t == 3 and ELL % 8 == 5
    f = (2, -1, 0, 0)
    nonunit = physical_multiply((2, 0, 1, 0), f)
    assert nonunit == (4, -2, 2, -1)
    affordable = [
        w
        for w in product(range(-isqrt(CAP), isqrt(CAP) + 1), repeat=4)
        if 0 < sum(z * z for z in w) <= CAP and is_native(w)
    ]
    assert min(sum(z * z for z in w) for w in affordable) == 5
    for seed, units_only in ((f, True), (nonunit, False)):
        s = t if units_only else 4 * t
        g, score = make_window(seed, s)
        ring = LocalRing(score + 1)
        # The added nonzero constant makes the prescribed seed an approximate root.
        actual = ring.evaluate(
            [ring.gaussian(z) for z in g], ring.tag(ring.project(seed))
        )
        assert valuation(actual, score + 1) == score
        selected, widths, singular, content, lifts = select(g, score, t, units_only)
        gaussian_ring = LocalRing(2 * score + 1)
        assert (
            valuation((resultant(g, gaussian_ring, seed), 0), 2 * score + 1)
            == 2 * score
        )
        truth = {
            w
            for w in affordable
            if resultant(g, gaussian_ring, w) % (ELL ** (2 * score)) == 0
            and (not units_only or valuation(ring.project(w), 1) == 0)
        }
        assert selected == truth and seed in selected and singular > 0 and lifts > 0
        print(
            "Seed energy; precision; degree; G(W) valuation; selected native words:",
            sum(z * z for z in seed),
            s,
            len(g) - 1,
            score,
            len(selected),
        )
        print(
            "Digit-tree widths, singular digits, maximum scanned content, unit Hensel lifts:",
            widths,
            singular,
            content,
            lifts,
        )
    print("Native words in the independently enumerated cap:", len(affordable))


if __name__ == "__main__":
    main()
