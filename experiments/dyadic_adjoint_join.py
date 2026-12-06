"""Acquire unknown dyadic shifts from child evaluations, then check the join.

The large fixture consists of finite arithmetic-progression registers. Only
evaluation oracles and a support bound are passed to the acquisition routine.
A separate exact Laurent-polynomial check validates the inferred operator.
"""

from collections import Counter
from dataclasses import dataclass
from itertools import product
from math import comb, isqrt, prod
from random import Random

from flint import fq_default_ctx, fq_default_poly_ctx

from weighted_stride_interpolation import Reading, decode


@dataclass(frozen=True)
class Run:
    start: int
    step: int
    count: int

    def evaluate(self, z):
        factor = z ** self.step
        if factor == 1:
            series = self.count % 2
        else:
            series = (factor ** self.count + 1) / (factor + 1)
        return z ** self.start * series

    def with_parity(self, parity):
        if self.step % 2 == 0:
            return self if self.start % 2 == parity else None
        skip = (parity - self.start) % 2
        count = (self.count + 1 - skip) // 2
        return Run(self.start + skip*self.step, 2*self.step, count) if count else None


def read(runs, z):
    return sum((run.evaluate(z) for run in runs), z*0)


def select(runs, parity):
    return [part for run in runs if (part := run.with_parity(parity)) is not None]


def adjoint_runs(runs, shift):
    pushes = [Run(2*r.start+shift, 2*r.step, r.count) for r in runs]
    pulls = [Run((r.start-shift)//2, r.step//2, r.count)
             if r.count > 1 else Run((r.start-shift)//2, 1, 1)
             for r in select(runs, shift % 2)]
    return pushes + pulls


def field_element(field, degree, rng):
    bits = rng.getrandbits(degree)
    return field([(bits >> i) & 1 for i in range(degree)])


def recurrence(seq):
    one = seq[0]**0
    current, backup = [one], [one]
    length, gap, prev = 0, 1, one
    for index, value in enumerate(seq):
        err = value + sum((current[i] * seq[index-i] for i in range(1, length+1)),
                          one*0)
        if err == 0:
            gap += 1
            continue
        old = current[:]
        current.extend([one*0] * max(0, gap + len(backup) - len(current)))
        ratio = err / prev
        for i, coeff in enumerate(backup):
            current[gap+i] += ratio * coeff
        if 2*length <= index:
            length, backup, prev, gap = index+1-length, old, err, 1
        else:
            gap += 1
    return current[:length+1]


def candidate_residues(prime, cap, height, values, parity, rng):
    order, power = 1, 2 % prime
    while power != 1:
        order += 1
        power = (power*2) % prime
    min_bits = height.bit_length() + 56 + (2*cap).bit_length()
    degree = order * ((min_bits + order - 1) // order)
    field = fq_default_ctx(2, degree)
    poly = fq_default_poly_ctx(field)
    group = 2**degree - 1
    for _ in range(80):
        draw = field_element(field, degree, rng)
        if draw != 0:
            alpha = draw ** (group // prime)
            if alpha != 1:
                break
    else:
        raise RuntimeError("small subgroup sampling limit")

    nodes = [alpha**i for i in range(prime)]
    def coefficients(z):
        f, odd, g = values(z)
        root = z.sqrt()
        froot, oddroot, _ = values(root)
        section = oddroot / root if parity else froot + oddroot
        return z**parity * f**2, section, g + odd

    for _ in range(80):
        beta = field_element(field, degree, rng)
        if beta == 0:
            continue
        options = []
        for j in range(1, 2*cap+1):
            z = beta * alpha**j
            a, b, u = coefficients(z)
            rev_a, rev_b, rev_u = coefficients(z**-1)
            lead = rev_a * a**2
            if lead == 0:
                break
            quartic = poly([rev_a*u**2 + b**2*rev_u, b**2*rev_b, 0, 0, lead])
            options.append([v for v, _ in quartic.roots()])
        if len(options) == 2*cap:
            break
    else:
        raise RuntimeError("regular offset sampling limit")

    residues = set()
    for seq in product(*options):
        coeff = recurrence(seq)
        degree_rec = len(coeff)-1
        if 1 <= degree_rec <= cap:
            prony = poly(list(reversed(coeff)))
            roots = [j for j, node in enumerate(nodes) if prony(node) == 0]
            if len(roots) == degree_rec:
                residues.update(roots)
    return tuple(sorted(residues)), prod(len(opts) for opts in options)


def bit_vector(value):
    return sum((int(c) & 1) << i for i, c in enumerate(value.to_list()))


def linear_fit(candidates, parity, values, height, rng):
    # Fresh field and a new evaluation. No acquisition point is reused.
    degree = height.bit_length() + len(candidates) + 90
    field = fq_default_ctx(2, degree)
    z = field_element(field, degree, rng)
    while z == 0:
        z = field_element(field, degree, rng)
    f, odd, g = values(z)
    root = z.sqrt()
    froot, oddroot, _ = values(root)
    section = oddroot/root if parity else froot+oddroot
    basis = {}
    for i, k in enumerate(candidates):
        shift = 2*k + parity
        col = bit_vector(z**shift * f**2 + z**(-k)*section)
        tag = 1 << i
        while col:
            pivot = col.bit_length()-1
            if pivot not in basis:
                basis[pivot] = (col, tag)
                break
            prev, mask = basis[pivot]
            col ^= prev
            tag ^= mask
    col, tag = bit_vector(g+odd), 0
    while col:
        pivot = col.bit_length()-1
        if pivot not in basis:
            return None
        prev, mask = basis[pivot]
        col ^= prev
        tag ^= mask
    return [2*k+parity for i, k in enumerate(candidates) if (tag >> i) & 1]


def acquire(values, height, cap, primes, parity, rng):
    radius = 3*(height+1)
    readings, branches = [], 0
    for prime in primes:
        residues, count = candidate_residues(prime, cap, height, values, parity, rng)
        branches += count
        if residues:
            readings.append(Reading(prime, residues, 1))
    denominator = (2*radius)**comb(cap, 2)
    paid = (prod(row.modulus for row in readings) + denominator-1)//denominator
    print(f"parity {parity}: {len(primes)} primes, {branches} moment tuples, "
          f"{len(readings)} nonempty lists, max list {max((len(r.residues) for r in readings), default=0)}")
    pool = []
    if paid > 1:
        # A measured shortness certificate can work below the generic degree bound.
        for degree in (cap, 2*cap, 4*cap):
            candidates = decode(readings, degree, radius, paid)
            if candidates is not None:
                pool = candidates
                break
    shifts = linear_fit(pool, parity, values, height, rng)
    print(f"  pooled exponents {pool}, independently fitted shifts {shifts}")
    return shifts


def exact_identity(runs):
    # Clear the finite geometric denominators; the remaining support is small.
    steps = sorted({r.step for r in runs if r.count > 1})
    support = set()
    for r in runs:
        if r.count == 1:
            terms, skip = {r.start}, None
        else:
            terms, skip = {r.start, r.start+r.step*r.count}, r.step
        for step in steps:
            if step != skip:
                terms ^= {i+step for i in terms}
        support ^= terms
    return not support


def make_fixture(bits, shifts):
    count = 2**bits
    left = [Run(1, 1, 1), Run(4, 8, count)]
    # Independently written positive right register branches.
    right = [Run(1, 1, 1)]
    for b in shifts:
        assert b % 8 == 0
        right += [Run(2+b, 1, 1), Run(8+b, 16, count), Run(2-b//2, 4, count)]
    return left, right


def main():
    primes = [x for x in range(3, 174, 2) if all(x % t for t in range(2, isqrt(x)+1))]
    left, right = make_fixture(52, (-(2**40)-328, 2**42+232))
    odd = select(left, 1)
    height = max(abs(v) for r in left+right for v in (r.start, r.start+(r.count-1)*r.step))
    def values(z):
        return read(left,z), read(odd,z), read(right,z)

    rng = Random(73619)
    fits = [acquire(values, height, 2, primes, p, rng) for p in (0, 1)]
    winners = []
    for fitted in fits:
        if fitted is None:
            continue
        columns = [r for b in fitted for r in adjoint_runs(left,b)]
        assert exact_identity(right+odd+columns)
        winners.append(fitted)
    assert len(winners) == 1
    parity = sum(r.count for r in odd) % 2
    assert parity == 1
    print("large join: 2^52+1 left records, fitted parity", parity)
    # This independent proof uses the actual register residues, no enumeration.
    assert all(r.start%4 in (0,1) for r in left)
    assert right[0].start == 1
    assert all((r.step%8 == 0 and r.start%8 == 0)
               or (r.start%4 == 2 and (r.count == 1 or r.step%4 == 0))
               for r in right[1:])
    assert left[1].start%8 == 4 and left[1].step%8 == 0
    for bits in (2, 4, 6):
        ls, rs = make_fixture(bits, (0, 8))
        def expand(data):
            return [r.start+i*r.step for r in data for i in range(r.count)]
        histogram = Counter(x-y for x in expand(ls) for y in expand(rs))
        assert histogram[0] == parity
        print(f"small {2**bits}: exact count {histogram[0]}, "
              f"{len(histogram)-1} distinct nonzero discrepancies")


if __name__ == "__main__":
    main()
