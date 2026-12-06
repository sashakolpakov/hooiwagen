"""Learn a carry section's signed Euler exponents and price its physical suffix."""

from collections import Counter
from fractions import Fraction
from math import comb, factorial, isqrt
from random import Random

from flint import fmpq, fmpq_mat, fmpz_poly

from blind_carry_sections import acquire_shapes, factor, positive_runs


def fraction(x):
    return Fraction(int(x.p), int(x.q))


def section_moments(numerator, v, tail, bound):
    """Return the Euler power sums of L from N=(1-Z^v) H L."""
    n = 4 * bound
    # The two series in the quotient have been divided by t so the denominator
    # has nonzero constant coefficient. N already starts at physical degree zero.
    num = [Fraction(sum(c * e**i for e, c in numerator.items()), factorial(i))
           for i in range(1, n + 2)]
    den = [Fraction(-(v**i), factorial(i)) for i in range(1, n + 2)]
    section = []
    for i, a in enumerate(num):
        section.append((a - sum(den[j] * section[i-j] for j in range(1, i+1))) / den[0])
    assert section[0] > 0
    log_section = [Fraction(0)]
    for i in range(1, n + 1):
        inner = sum(j * log_section[j] * section[i-j] for j in range(1, i))
        log_section.append((i * section[i] - inner) / (i * section[0]))
    powers = []
    for k in range(2, n+1, 2):
        s = log_section[k] * (k * factorial(k)) / fraction(fmpq.bernoulli(k))
        s -= ((1 << k)-1) * sum(w**k for w in tail)
        if s.denominator != 1:
            raise ValueError("nonintegral Euler moment")
        powers.append(s.numerator)
    return powers


def solve_sparse_signed(powers, bound):
    """Signed Prony on d^2, starting with its first (nonconstant) power."""
    hankel = fmpq_mat([[powers[i+j] for j in range(bound)] for i in range(bound)])
    rank = hankel.rank()
    if rank == 0:
        if any(powers):
            raise ValueError("inconsistent zero rank")
        return {}
    h = fmpq_mat([[powers[i+j] for j in range(rank)] for i in range(rank)])
    coeff = h.solve(fmpq_mat([[-powers[i+rank]] for i in range(rank)]))
    poly_coeffs = [fraction(x[0]) for x in coeff.tolist()] + [Fraction(1)]
    if any(x.denominator != 1 for x in poly_coeffs):
        raise ValueError("locator is not integral")
    roots = fmpz_poly([x.numerator for x in poly_coeffs]).roots()
    sites = sorted(int(x) for x, multiplicity in roots
                   if multiplicity == 1 and x > 0 and isqrt(x)**2 == x)
    if len(sites) != rank:
        raise ValueError("locator does not have distinct positive square roots")
    vandermonde = fmpq_mat([[x**(i+1) for x in sites] for i in range(rank)])
    values = vandermonde.solve(fmpq_mat([[n] for n in powers[:rank]]))
    exponents = {}
    for x, value in zip(sites, values.tolist()):
        nu = fraction(value[0])
        if nu.denominator != 1 or nu == 0:
            raise ValueError("invalid signed multiplicity")
        exponents[isqrt(x)] = nu.numerator
    if sum(exponents.values()) or any(sum(nu*d**(2*j) for d, nu in exponents.items()) != p
                                         for j, p in enumerate(powers, 1)):
        raise ValueError("signed moments do not recompose")
    return exponents


def verify(numerator, v, tail, exponents, p, z):
    """One evaluation of the cleared identity, with both degree and height checked."""
    content = numerator[0]
    pos = {d: n for d, n in exponents.items() if n > 0}
    neg = {d: -n for d, n in exponents.items() if n < 0}
    norm_bound = (sum(abs(c) for c in numerator.values()) << sum(neg.values()))
    norm_bound += abs(content) << (1 + len(tail) + sum(pos.values()))
    degree_bound = max(max(numerator) + sum(d*n for d,n in neg.items()),
                       v + sum(tail) + sum(d*n for d,n in pos.items()))
    assert norm_bound < p and degree_bound * (1 << 128) < p
    left = sum(c*pow(z,e,p) for e,c in numerator.items()) % p
    right = content * (1-pow(z,v,p)) % p
    for w in tail:
        right = right * (1+pow(z,w,p)) % p
    for d,n in neg.items():
        left = left * pow(1-pow(z,d,p),n,p) % p
    for d,n in pos.items():
        right = right * pow(1-pow(z,d,p),n,p) % p
    return left == right


def one_direction_read(numerator, exponents, target):
    """v=1 and one positive Euler direction suffice for both replay inputs."""
    pos = [(d,n) for d,n in exponents.items() if n>0]
    if len(pos)!=1:
        raise ValueError("replay counter expects one positive direction")
    step, order = pos[0]
    expansion = dict(numerator)
    for d,nu in exponents.items():
        if nu >= 0:
            continue
        result = Counter()
        for j in range(-nu+1):
            multiplier = (-1)**j * comb(-nu,j)
            for e,c in expansion.items():
                result[e+j*d] += multiplier*c
        expansion = {e:c for e,c in result.items() if c}
    # Sum binom(k+order-1,order-1) for k <= floor((target-e)/step).
    total = sum(c * comb((target-e)//step+order,order)
                for e,c in expansion.items() if e<=target)
    value, remainder = divmod(total, numerator[0])
    assert not remainder
    return value


def root_measurement(prefix, tail_length, extra):
    """Build the measured step-2 runs without writing the long binary interval."""
    numerator = {0: 1, 2*tail_length: -1}
    for w in prefix:
        numerator = factor(numerator,w)
    for w in extra:
        numerator = factor(numerator,2*w)
    runs = []
    for parity in (0,1):
        jumps = {(e-parity)//2:c for e,c in numerator.items() if e%2==parity}
        for a,n,c in positive_runs(jumps):
            runs.append((2*a+parity,n,c))
    return runs


def fixture(prefix, tail_length, extra, bound, label):
    runs = root_measurement(prefix,tail_length,extra)
    section_table = acquire_shapes(runs,2,2)
    tail = [1 << j for j in range(tail_length.bit_length()-1)] + extra
    extra_counts = {0:1}
    for w in extra:
        extra_counts = factor(extra_counts,w)
    rng = Random(151)
    p = (1 << 521)-1
    for i, shape in enumerate(section_table.shapes):
        numerator = dict(shape)
        exponents = solve_sparse_signed(section_moments(numerator,1,tail,bound),bound)
        # Fixed replay evaluations are reproducible arithmetic checks. Fresh
        # random points give the PIT confidence stated in the accompanying note.
        assert all(verify(numerator,1,tail,exponents,p,rng.randrange(1,p)) for _ in range(4))
        probes = {-1,0,1,7,16,20,tail_length-1,tail_length,tail_length+7,
                  tail_length+max(extra_counts)-1,tail_length+max(extra_counts),1<<201}
        probes.update(rng.randrange(tail_length*2) for _ in range(32))
        for target in probes:
            expected = sum(c for e,c in extra_counts.items() if 0 <= target-e < tail_length)
            assert one_direction_read(numerator,exponents,target) == expected
        print(f"{label} section {i}: {len(runs)} measured runs, {len(numerator)} endpoint terms, "
              f"Euler {exponents}, {len(probes)} checked counts")


def main():
    g, l = (1 << 28)+1, (1 << 40)+1
    u, v = g*(l+1), g*l
    tail_length, extra = 1 << 95, [7,7,7,17]
    fixture([u-v,u+v],tail_length,extra,3,"dyadic obstruction")
    print(f"  sparse-translate lower bound {l} for every carry diameter below {g}")
    repeat = 8
    fixture([1] + [2*g]*repeat,tail_length,extra,4,"general repeated-prefix cut")


if __name__ == "__main__":
    main()
