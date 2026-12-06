"""List invariant projective lines in a dyadic real cyclotomic quotient.

The default checks compare the entire digit tree to direct projective enumeration.
Core ring arithmetic and the exhaustive checks need only the standard library.
"""

import argparse
import json
from itertools import product
from math import gcd, isqrt
from random import Random


def convolution(left, right):
    out = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            out[i + j] += a * b
    return out


class RealDyadicRing:
    """Power basis in w=2-X-X^-1, with all arithmetic modulo 2^k."""

    def __init__(self, degree, precision, sigma_step=1):
        if degree < 1 or degree & (degree - 1) or precision < 1 or sigma_step < 0:
            raise ValueError("Require dyadic real degree, positive precision and nonnegative step")
        self.m = degree
        self.k = precision
        self.modulus = 1 << precision
        self.mask = self.modulus - 1
        self.depth = degree * precision
        self.step = sigma_step % degree
        self.fixed_degree = gcd(sigma_step, degree)
        polynomial = [-2, 1]
        while len(polynomial) <= degree:
            polynomial = convolution(polynomial, polynomial)
            polynomial[0] -= 2
        self.polynomial = tuple(polynomial)
        self.zero = (0,) * degree
        self.one = self.number(1)
        self.w = self.reduce_polynomial([0, 1])
        # The generator X -> X^3 maps w to w(3-w)^2.
        image = self.w
        for _ in range(self.step):
            other = self.sub(self.number(3), image)
            image = self.mul(image, self.mul(other, other))
        powers = [self.one]
        for _ in range(1, degree):
            powers.append(self.mul(powers[-1], image))
        self.sigma_powers = powers

    def number(self, value):
        return (value & self.mask,) + (0,) * (self.m - 1)

    def reduce_polynomial(self, coefficients):
        values = list(coefficients)
        for j in reversed(range(self.m, len(values))):
            leading = values[j]
            for i, c in enumerate(self.polynomial[:-1]):
                values[j - self.m + i] -= leading * c
        values.extend([0] * max(0, self.m - len(values)))
        return tuple(z & self.mask for z in values[:self.m])

    def add(self, left, right):
        return tuple((a + b) & self.mask for a, b in zip(left, right, strict=True))

    def sub(self, left, right):
        return tuple((a - b) & self.mask for a, b in zip(left, right, strict=True))

    def mul(self, left, right):
        return self.reduce_polynomial(convolution(left, right))

    def sigma(self, value):
        out = [0] * self.m
        for a, power in zip(value, self.sigma_powers, strict=True):
            if a:
                for j, b in enumerate(power):
                    out[j] += a * b
        return tuple(z & self.mask for z in out)

    def depth_bits(self, depth):
        return [max(0, (depth - j + self.m - 1) // self.m) for j in range(self.m)]

    def valuation(self, value):
        return min((j + self.m * ((a & -a).bit_length() - 1)
                    for j, a in enumerate(value) if a), default=self.depth)

    def extend_digit(self, value, depth):
        # 2^q*w^j has valuation qm+j and generates that one-bit layer.
        result = list(value)
        q, j = divmod(depth, self.m)
        result[j] += 1 << q
        return tuple(result)

    def is_unit(self, value):
        return bool(value[0] & 1)

    def inverse(self, value):
        if not self.is_unit(value):
            raise ValueError("Only units can be inverted")
        x = self.one
        for _ in range((self.depth - 1).bit_length()):
            x = self.mul(x, self.sub(self.number(2), self.mul(value, x)))
        assert self.mul(x, value) == self.one
        return x

    def determinant(self, mat):
        a, b, c, d = mat
        return self.sub(self.mul(a, d), self.mul(b, c))

    def fixed(self, mat, chart, x, depth):
        a, b, c, d = mat
        y = self.sigma(x)
        if chart == 0:  # (x,1)
            lhs = self.add(self.mul(a, y), b)
            rhs = self.mul(x, self.add(self.mul(c, y), d))
        else:  # (1,x), x is a nonunit
            lhs = self.add(c, self.mul(d, y))
            rhs = self.mul(x, self.add(a, self.mul(b, y)))
        return self.valuation(self.sub(lhs, rhs)) >= depth


def projective_tree(ring, matrix):
    """Each output is represented once, using the second coordinate when it is a unit."""
    if not ring.is_unit(ring.determinant(matrix)):
        raise ValueError("The projective predictor must have unit determinant")
    level = [(0, ring.zero), (0, ring.one), (1, ring.zero)]
    counts = []
    tests = 0
    for depth in range(1, ring.depth + 1):
        tests += len(level)
        active = [line for line in level if ring.fixed(matrix, *line, depth)]
        counts.append(len(active))
        if depth == ring.depth:
            return active, counts, tests
        level = [(chart, child) for chart, x in active
                 for child in (x, ring.extend_digit(x, depth))]
    raise AssertionError("positive precision was required")


def exhaustive_projective(ring, matrix, depth):
    """Verify via both coordinates of the image using a determinant, with no parent pruning."""
    words = product(*(range(1 << bits) for bits in ring.depth_bits(depth)))
    a, b, c, d = matrix
    lines = set()
    for word in words:
        charts = [(0, word, ring.one)]
        if not ring.is_unit(word):
            charts.append((1, ring.one, word))
        for chart, s, t in charts:
            ss, tt = ring.sigma(s), ring.sigma(t)
            projected_s = ring.add(ring.mul(a, ss), ring.mul(b, tt))
            projected_t = ring.add(ring.mul(c, ss), ring.mul(d, tt))
            det = ring.sub(ring.mul(s, projected_t), ring.mul(t, projected_s))
            if ring.valuation(det) >= depth:
                lines.add((chart, word))
    return lines


def exhaustive_checks():
    rng = Random(8103)
    results = []
    for degree, precision, step in [(2, 3, 1), (4, 2, 1), (4, 2, 2), (4, 2, 0)]:
        ring = RealDyadicRing(degree, precision, step)
        fixed_words = sum(ring.sigma(x) == x
                          for x in product(range(ring.modulus), repeat=degree))
        if ring.fixed_degree == 1:
            assert fixed_words == degree * ring.modulus
        matrices = [(ring.one, ring.zero, ring.zero, ring.one),
                    (ring.w, ring.one, ring.one, ring.zero)]
        while len(matrices) < 6:
            mat = tuple(tuple(rng.randrange(ring.modulus) for _ in range(degree))
                        for _ in range(4))
            if ring.is_unit(ring.determinant(mat)):
                matrices.append(mat)
        terminal = []
        max_width = 0
        full_tests = 0
        for mat in matrices:
            lines, counts, tests = projective_tree(ring, mat)
            for depth, count in enumerate(counts, 1):
                direct = exhaustive_projective(ring, mat, depth)
                assert len(direct) == count
                assert count <= 1 + depth * fixed_words
                if depth == ring.depth:
                    assert direct == set(lines)
            terminal.append(len(lines))
            max_width = max(max_width, *counts)
            full_tests += tests
        results.append({"real_degree": degree, "precision_bits": precision,
                        "galois_step": step, "fixed_scalars": fixed_words,
                        "matrix_count": len(matrices), "terminal_line_counts": terminal,
                        "maximum_live_width": max_width, "tree_tests": full_tests})
    return results


def real_affine_sources(n, p, omega, count):
    """List the first actual u+X in the evaluation ideal, in exact energy order."""
    m = n // 2
    cap = 1
    while True:
        candidates = []

        def visit(prefix, spent):
            j = len(prefix)
            if j == m:
                word = prefix + [0] + [-a for a in reversed(prefix[1:])]
                word[1] += 1
                if sum(x * pow(omega, i, p) for i, x in enumerate(word)) % p == 0:
                    candidates.append((spent, tuple(word), tuple(prefix)))
                return
            radius = isqrt(cap - spent) + 1
            for digit in range(-radius, radius + 1):
                if j == 0:
                    cost = digit * digit
                elif j == 1:
                    cost = (digit + 1) ** 2 + digit * digit
                else:
                    cost = 2 * digit * digit
                if spent + cost <= cap:
                    visit(prefix + [digit], spent + cost)

        visit([], 0)
        if len(candidates) >= count:
            return sorted(candidates)[:count], cap
        cap *= 2


def from_real_digits(ring, digits):
    """Convert 1, C_1, ..., C_(m-1) into the w power basis."""
    value = ring.number(digits[0])
    a = ring.sub(ring.number(2), ring.w)
    previous, current = ring.number(2), a
    for digit in digits[1:]:
        value = ring.add(value, ring.mul(ring.number(digit), current))
        previous, current = current, ring.sub(ring.mul(a, current), previous)
    return value


def physical_real(ring, element):
    """Horner evaluation at w=2-X-X^-1 in the physical negacyclic basis."""
    result = [0] * (2 * ring.m)
    for coefficient in reversed(element):
        forward = [-result[-1]] + result[:-1]
        backward = result[1:] + [-result[0]]
        result = [(2 * a - b - c) & ring.mask
                  for a, b, c in zip(result, forward, backward, strict=True)]
        result[0] = (result[0] + coefficient) & ring.mask
    return result


def apply_matrix(ring, mat, s, t):
    a, b, c, d = mat
    return (ring.add(ring.mul(a, s), ring.mul(b, t)),
            ring.add(ring.mul(c, s), ring.mul(d, t)))


def predictor_from_source(ring, u):
    """Build C and C sigma(C)^-1 from u and w, with determinant one."""
    c = (ring.add(ring.one, ring.mul(u, ring.w)), u, ring.w, ring.one)
    assert ring.determinant(c) == ring.one
    sa, sb, sc, sd = map(ring.sigma, c)
    col1 = apply_matrix(ring, c, sd, ring.sub(ring.zero, sc))
    col2 = apply_matrix(ring, c, ring.sub(ring.zero, sb), sa)
    return c, (col1[0], col2[0], col1[1], col2[1])


def native_readout(ring, slopes, p, omega, bound):
    """Price both native translations, using no known physical word."""
    assert 4 * bound < ring.modulus ** 2
    words = set()
    transverse = 0
    for first in slopes:
        for second in slopes:
            diff = ring.sub(second, first)
            if not ring.is_unit(diff):
                continue
            transverse += 1
            moved_b = ring.mul(ring.number(p), ring.inverse(diff))
            a = physical_real(ring, ring.mul(first, moved_b))
            b = physical_real(ring, moved_b)
            ab = [(x + y) & ring.mask
                  for x, y in zip(a, [-b[-1]] + b[:-1], strict=True)]
            for e in (0, p):
                word = ab[:]
                word[1] = (word[1] - e) & ring.mask
                centered = tuple((z + ring.modulus // 2) % ring.modulus - ring.modulus // 2
                                 for z in word)
                length = sum(z*z for z in centered)
                if 0 < length <= bound and sum(z * pow(omega, i, p)
                                                for i, z in enumerate(centered)) % p == 0:
                    words.add(centered)
    return words, transverse


def independent_ball(n, p, omega, bound):
    """Join the two physical coordinate halves directly at every affordable energy."""
    def half(start):
        weights = [pow(omega, i, p) for i in range(start, start + n // 2)]

        def visit(prefix, energy, residue):
            if len(prefix) == len(weights):
                yield energy, residue % p, tuple(prefix)
                return
            radius = isqrt(bound - energy)
            w = weights[len(prefix)]
            for digit in range(-radius, radius + 1):
                yield from visit(prefix + [digit], energy + digit*digit, residue + digit*w)

        yield from visit([], 0, 0)

    buckets = {}
    for cost, key, word in half(0):
        buckets.setdefault(key, []).append((cost, word))
    return {left + right for right_cost, key, right in half(n // 2)
            for left_cost, left in buckets.get(-key % p, ())
            if 0 < left_cost + right_cost <= bound}


def native_replay():
    n, p, omega, k = 8, 1889, 478, 3
    ring = RealDyadicRing(n // 2, k)
    bound = ring.modulus**2 // 4 - 1
    assert pow(omega, n, p) == p - 1
    sources, cap = real_affine_sources(n, p, omega, 4)
    direct = [from_real_digits(ring, digits) for _, _, digits in sources]
    matrix, predictor = predictor_from_source(ring, direct[0])
    lines, widths, tests = projective_tree(ring, predictor)
    finite = [x for chart, x in lines if chart == 0]
    answers, pairs = native_readout(ring, finite, p, omega, bound)
    cost = lambda v: sum(z*z for z in v)
    best = min(map(cost, answers))
    winners = sorted(v for v in answers if cost(v) == best)
    bare_answers, _ = native_readout(ring, direct, p, omega, bound)

    # A strict sublibrary uses only projective scalars from Z/MZ before applying C.
    rational = set()
    rational_lines = [(ring.number(j), ring.one) for j in range(ring.modulus)]
    rational_lines += [(ring.one, ring.number(j)) for j in range(0, ring.modulus, 2)]
    for s, t in rational_lines:
        a, b = apply_matrix(ring, matrix, s, t)
        if ring.is_unit(b):
            rational.add(ring.mul(a, ring.inverse(b)))
    rational_answers, _ = native_readout(ring, rational, p, omega, bound)

    all_short = independent_ball(n, p, omega, best)
    assert set(winners) <= all_short and min(map(cost, all_short)) == best
    assert best == 9 and len(winners) == 1 and len(all_short) == 16
    assert not bare_answers and not rational_answers
    return {"n": n, "p": p, "omega": omega, "modulus": ring.modulus,
            "original_budget": bound, "source_search_cap": cap,
            "source_energies": [s[0] for s in sources],
            "source": sources[0][1], "projective_lines": len(lines),
            "finite_slopes": len(finite), "maximum_live_width": max(widths),
            "tree_tests": tests, "unit_difference_pairs": pairs,
            "least_from_four_bare_slopes": min(map(cost, bare_answers), default=None),
            "least_from_rational_projective_scalars": min(map(cost, rational_answers), default=None),
            "certified_minimum": best, "minimum_words_recovered": len(winners),
            "minimum_words_in_independent_check": len(all_short), "witness": winners[0]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native-only", action="store_true", help="skip the exhaustively checked small rings")
    args = parser.parse_args()
    result = {"native": native_replay()}
    if not args.native_only:
        result["ring_checks"] = exhaustive_checks()
    print(json.dumps(result, indent=2))
