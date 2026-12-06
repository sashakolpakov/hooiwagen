"""Recover the integral hull of bit vectors on an attained one-dimensional AP.

The large score consists of two 70-bit doubling chains with z - 9y = 0.
A supplied full-rank seed comes from explicit points of the same AP. Each
unsatisfied HNF character returns an actual new point by bisection on z.
"""

from collections import Counter
from dataclasses import dataclass, field
from math import gcd, lcm
from random import Random

from flint import fmpz_mat


def bits(z, width):
    return [(z >> j) & 1 for j in range(width)]


def ceil_div(a, b):
    return -((-a) // b)


def floor_sum(n, modulus, slope, offset):
    """Sum floor((slope*j+offset)/modulus) for 0 <= j < n, using Euclid."""
    assert n >= 0 and modulus > 0 and min(slope, offset) >= 0
    total = 0
    while True:
        a, slope = divmod(slope, modulus)
        b, offset = divmod(offset, modulus)
        total += a * n * (n - 1) // 2 + b * n
        high = slope * n + offset
        if high < modulus:
            return total
        n, offset = divmod(high, modulus)
        slope, modulus = modulus, slope


def intercept_congruences(a, h, b, q):
    """The intersection of a mod h and b mod q, in canonical coordinates."""
    g = gcd(h, q)
    if (b - a) % g:
        return None
    scale = q // g
    k = ((b - a) // g * pow(h // g, -1, scale)) % scale if scale > 1 else 0
    period = h * scale
    return (a + k * h) % period, period


@dataclass
class WindowOracle:
    width: int
    stride: int
    residue: int = 0
    modulus_queries: Counter = field(default_factory=Counter)
    period_calls: int = 0

    def count_interval(self, lo, hi, congruence, bit_test=None):
        if congruence is None:
            return 0
        start, step = congruence
        first = start + ceil_div(lo - start, step) * step
        if first >= hi:
            return 0
        length = 1 + (hi - 1 - first) // step
        if bit_test is None:
            return length
        self.period_calls += 1
        j, value = bit_test
        half = 1 << j
        period = 2 * half
        ones = (floor_sum(length, period, step, first + half)
                - floor_sum(length, period, step, first))
        return ones if value else length - ones

    def hits(self, lo, hi, coefficients, modulus):
        """Count AP points annihilated by a radix row plus at most one bit."""
        raw = self.residue, self.stride
        if modulus == 1:
            return self.count_interval(lo, hi, raw)
        if modulus % 2:
            ratios = Counter((c * pow(1 << j, -1, modulus)) % modulus
                             for j, c in enumerate(coefficients))
            carrier = ratios.most_common(1)[0][0]
        else:
            carrier = coefficients[0] % modulus
        errors = [(j, (c - carrier * (1 << j)) % modulus)
                  for j, c in enumerate(coefficients) if (c - carrier * (1 << j)) % modulus]
        if len(errors) > 1:
            raise ValueError("this fixture oracle requires at most one exceptional binary place")
        g = gcd(carrier, modulus)
        period = modulus // g
        inverse = pow(carrier // g, -1, period) if period > 1 else 0

        def section(shift, bit_test):
            if shift % g:
                return 0
            demanded = (-(shift // g) * inverse) % period
            section_ap = intercept_congruences(*raw, demanded, period)
            return self.count_interval(lo, hi, section_ap, bit_test)

        if not errors:
            return section(0, None)
        j, delta = errors[0]
        return section(0, (j, 0)) + section(delta, (j, 1))

    def deficit(self, lo, hi, coefficients, prime, power):
        """Sum phi(q) - Ramanujan_q(<coefficients,bits>) on this interval."""
        q = prime ** power
        self.modulus_queries[q] += 1
        population = self.count_interval(lo, hi, (self.residue, self.stride))
        lower = self.hits(lo, hi, coefficients, q // prime)
        total = self.hits(lo, hi, coefficients, q)
        assert 0 <= total <= lower <= population
        return (q - q // prime) * (population - lower) + q * (lower - total)

    def witness(self, coefficients, prime, power):
        lo, hi = 0, 1 << self.width
        if self.deficit(lo, hi, coefficients, prime, power) == 0:
            return None
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if self.deficit(lo, mid, coefficients, prime, power):
                hi = mid
            else:
                lo = mid
        assert lo % self.stride == self.residue
        value = sum(c*b for c, b in zip(coefficients, bits(lo, self.width)))
        assert value % (prime ** power)
        return lo


def row_hnf(rows):
    h = fmpz_mat(rows).hnf()
    return fmpz_mat([row for row in h.tolist() if any(row)])


def prime_powers(n):
    """The seed indices in this replay are tiny and factored by trial division."""
    prime = 2
    while prime * prime <= n:
        exponent = 0
        while n % prime == 0:
            n //= prime
            exponent += 1
        if exponent:
            yield prime, exponent
        prime += 1
    if n > 1:
        yield n, 1


def obstructions(h):
    """A row v is in the full-rank HNF lattice iff v*H^{-1} is integral."""
    inverse = h.inv()
    for j in range(inverse.ncols()):
        col = [inverse[i, j] for i in range(inverse.nrows())]
        denominator = lcm(*(int(x.q) for x in col))
        coefficients = [int(x.p) * (denominator // int(x.q)) for x in col]
        for prime, exponent in prime_powers(denominator):
            for power in range(1, exponent + 1):
                yield coefficients, prime, power


def augment(oracle, seeds):
    h = row_hnf([bits(z, oracle.width) for z in seeds])
    assert h.nrows() == oracle.width
    indices = [abs(int(h.det()))]
    witnesses = []
    while True:
        for coefficients, prime, power in obstructions(h):
            z = oracle.witness(coefficients, prime, power)
            if z is None:
                continue
            h = row_hnf(h.tolist() + [bits(z, oracle.width)])
            index = abs(int(h.det()))
            assert index < indices[-1] and indices[-1] % index == 0
            witnesses.append((prime ** power, z))
            indices.append(index)
            break
        else:
            return h, indices, witnesses


def seed_points(width):
    # A reproducible proper subfamily with a one-bit defect in its mod-27
    # normal. Every point is feasible in the original z=9y chain graph.
    points = {9*k*(1 << j) for j in range(width) for k in range(1, 12)
              if 9*k*(1 << j) < (1 << width)}
    middle = width // 2
    return sorted(z for z in points if (z + 9*((z >> middle) & 1)) % 27 == 0)


def small_calibration():
    rng = Random(2709)
    tested = 0
    for prime in (2, 3, 5):
        for _ in range(32):
            width = rng.randrange(5, 11)
            stride = rng.randrange(1, 20)
            oracle = WindowOracle(width, stride, rng.randrange(stride))
            power = rng.randrange(1, 5)
            q = prime ** power
            carrier = rng.randrange(q)
            row = [(carrier * (1 << j)) % q for j in range(width)]
            exception = rng.randrange(1, width)  # for even q, leave the unit bit as the carrier
            row[exception] += rng.randrange(q)
            lo = rng.randrange(1 << width)
            hi = rng.randrange(lo, (1 << width) + 1)
            reference = 0
            for z in range(lo, hi):
                if z % stride != oracle.residue:
                    continue
                score = sum(a*b for a, b in zip(row, bits(z, width)))
                if score % q:
                    reference += q if score % (q // prime) == 0 else q - q // prime
            assert oracle.deficit(lo, hi, row, prime, power) == reference
            tested += 1
    small = WindowOracle(11, 9)
    h, indices, witnesses = augment(small, seed_points(11))
    all_points = list(range(0, 1 << 11, 9))
    direct = row_hnf([bits(z, 11) for z in all_points])
    assert h == direct and indices == [27,9] and witnesses[0][0] == 27
    print(f"small: {tested} independent interval fingerprints over powers of 2,3,5; "
          f"all {len(all_points)} chain solutions give the same rank-11 HNF")


def large_case():
    oracle = WindowOracle(70, 9)
    seeds = seed_points(70)
    h, indices, witnesses = augment(oracle, seeds)
    assert indices == [27, 9] and len(witnesses) == 1
    assert witnesses[0][0] == 27
    assert h.nrows() == oracle.width
    assert all(sum(int(row[j])*(1 << j) for j in range(70)) % 9 == 0 for row in h.tolist())
    # Its index equals the index of the original integer normal 2^j mod 9.
    # This is a separate exact audit, never used to accept or stop augmentation.
    assert abs(int(h.det())) == 9 and (1 << 69) % 9 != 0
    population = 1 + ((1 << 70) - 1) // 9
    print(f"large: {population} attained points in 0 <= z < 2^70, z=9y; "
          f"{len(seeds)} attained seed rows of rational rank 70")
    print(f"  indices {indices}, (failed modulus, actual new z) {witnesses}")
    print(f"  exact fingerprint queries {dict(sorted(oracle.modulus_queries.items()))}, "
          f"{oracle.period_calls} nonempty bit-period intersections; retained index 9")


if __name__ == "__main__":
    small_calibration()
    large_case()
