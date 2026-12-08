"""Pollack--Trevino Section 4, with exact Gaussian/Hurwitz arithmetic.

No primality/factorization oracle. The public routine defaults to SystemRandom;
an injected uniform randrange source permits reproducible testing. The small
table is constant size. Runtime claim: unconditional expected polynomial bit
cost, not the paper's optimized arithmetic-operation count.
"""
from collections import Counter
from math import gcd, isqrt
from random import SystemRandom
from time import perf_counter

SMALL = ((0,0,0,0),(1,0,0,0),(1,1,0,0),(1,1,1,0),(2,0,0,0),
         (2,1,0,0),(2,1,1,0),(2,1,1,1),(2,2,0,0),(3,0,0,0),
         (3,1,0,0),(3,1,1,0),(2,2,2,0),(3,2,0,0),(3,2,1,0),
         (3,2,1,1),(4,0,0,0),(4,1,0,0),(3,3,0,0),(3,3,1,0),(4,2,0,0))

class Arithmetic:
    def __init__(self):
        self.work = Counter()

    def note(self, *values):
        for value in values:
            if isinstance(value, (list, tuple)):
                self.note(*value)
            else:
                self.work['max_observed_integer_bits'] = max(
                    self.work['max_observed_integer_bits'], abs(value).bit_length())

    def gmul(self, a, b):
        self.work['gaussian_products'] += 1
        terms = (a[0]*b[0], a[1]*b[1], a[0]*b[1], a[1]*b[0])
        answer = (terms[0]-terms[1], terms[2]+terms[3])
        self.note(a,b,terms,answer)
        return answer

    def gnorm(self, a):
        squares = tuple(x*x for x in a)
        answer = sum(squares)
        self.note(squares,answer)
        return answer

    def ggcd(self, a, b):
        while b != (0,0):
            self.work['gaussian_gcd_steps'] += 1
            norm = self.gnorm(b)
            num = self.gmul(a,(b[0],-b[1]))
            quotient = tuple((2*x+norm)//(2*norm) for x in num)
            product = self.gmul(quotient,b)
            remainder = tuple(x-y for x,y in zip(a,product))
            assert 2*self.gnorm(remainder) <= norm
            a,b = b,remainder
        return a

    def raw_hamilton(self, a, b):
        terms = ((a[0]*b[0],-a[1]*b[1],-a[2]*b[2],-a[3]*b[3]),
                 (a[0]*b[1],a[1]*b[0],a[2]*b[3],-a[3]*b[2]),
                 (a[0]*b[2],-a[1]*b[3],a[2]*b[0],a[3]*b[1]),
                 (a[0]*b[3],a[1]*b[2],-a[2]*b[1],a[3]*b[0]))
        answer = tuple(map(sum,terms))
        self.note(a,b,terms,answer)
        return answer

    def hmul(self, a, b):
        # Hurwitz quaternions are represented by their doubled coordinates.
        self.work['quaternion_products'] += 1
        raw = self.raw_hamilton(a,b)
        assert all(x%2 == 0 for x in raw)
        answer = tuple(x//2 for x in raw)
        assert all((x-answer[0])%2 == 0 for x in answer)
        return answer

    def hnorm(self, a):
        assert all((x-a[0])%2 == 0 for x in a)
        squares = tuple(x*x for x in a)
        total = sum(squares)
        self.note(squares,total)
        assert total%4 == 0
        return total//4

    def hright_gcd(self, a, b):
        while any(b):
            self.work['hurwitz_gcd_steps'] += 1
            norm = self.hnorm(b)
            numerator = self.raw_hamilton(a,(b[0],-b[1],-b[2],-b[3]))
            denominator = 4*norm
            # a*conj(b)/N(b) has coordinates numerator/denominator.
            integer = tuple(2*((2*x+denominator)//(2*denominator)) for x in numerator)
            half = tuple(2*(x//denominator)+1 for x in numerator)
            distances = []
            for candidate in (integer,half):
                errors = tuple(2*x-q*denominator for x,q in zip(numerator,candidate))
                squared = tuple(x*x for x in errors)
                distances.append(sum(squared))
                self.note(errors,squared,distances[-1])
            use_half = distances[1] < distances[0]
            self.work['hurwitz_half_quotients' if use_half else 'hurwitz_integer_quotients'] += 1
            quotient = half if use_half else integer
            product = self.hmul(quotient,b)
            remainder = tuple(x-y for x,y in zip(a,product))
            assert 2*self.hnorm(remainder) <= norm
            a,b = b,remainder
        return a

    def integralize(self, quaternion):
        norm = self.hnorm(quaternion)
        if all(x%2 == 0 for x in quaternion):
            self.work['gcd_already_integral'] += 1
            return tuple(x//2 for x in quaternion)
        for mask in range(16):
            self.work['integralizing_units_tried'] += 1
            unit = tuple(1 if mask>>j&1 else -1 for j in range(4))
            assert self.hnorm(unit) == 1
            answer = self.hmul(unit,quaternion)
            assert self.hnorm(answer) == norm
            if all(x%2 == 0 for x in answer):
                self.work['half_integral_gcds_normalized'] += 1
                return tuple(x//2 for x in answer)
        raise AssertionError('No integral norm-one-unit associate')

    def primes(self, limit):
        sieve = bytearray(b'\x01')*(limit+1)
        sieve[:2] = b'\x00\x00'
        for p in range(2,isqrt(limit)+1):
            if sieve[p]:
                for multiple in range(p*p,limit+1,p):
                    self.work['sieve_marks'] += 1
                    sieve[multiple] = 0
        result = [p for p in range(2,limit+1) if sieve[p]]
        self.work['small_primes_sieved'] += len(result)
        return result

    def small_pair(self, p):
        if p == 2:
            return (1,1)
        assert p%4 == 1
        for x in range(isqrt(p),-1,-1):
            self.work['small_prime_pair_trials'] += 1
            y = isqrt(p-x*x)
            if x*x+y*y == p:
                return (x,y)
        raise AssertionError('Small sieved prime has no two-square representation')


def four_squares(value, rng=None):
    if type(value) is not int or value < 0:
        raise ValueError('Require a nonnegative integer')
    rng = SystemRandom() if rng is None else rng
    started = perf_counter()
    arithmetic = Arithmetic()
    work = arithmetic.work
    work['calls'] = 1
    arithmetic.note(value)
    input_bits = value.bit_length()

    def finish(answer):
        assert len(answer) == 4 and all(type(x) is int for x in answer)
        assert sum(x*x for x in answer) == value
        work['final_norm_checks'] += 1
        arithmetic.note(answer,tuple(x*x for x in answer))
        return {'input':value,'squares':list(answer),'input_bits':input_bits,
                'seconds':perf_counter()-started,'work':dict(work),
                'uniform_source':'SystemRandom' if isinstance(rng,SystemRandom) else type(rng).__name__}

    if value <= 20:
        work['constant_table_hits'] += 1
        return finish(SMALL[value])

    primes = arithmetic.primes(input_bits)
    pairs = {p:arithmetic.small_pair(p) for p in primes if p == 2 or p%4 == 1}
    reduced = value
    prefactor = (1,0)
    for p,pair in pairs.items():
        while True:
            work['preprocessing_trial_divisions'] += 1
            quotient,remainder = divmod(reduced,p)
            if remainder:
                break
            reduced = quotient
            prefactor = arithmetic.gmul(prefactor,pair)
            work['preprocessing_factors_removed'] += 1
    assert reduced%2 == 1
    if reduced <= 20:
        work['constant_table_hits'] += 1
        base = tuple(2*x for x in SMALL[reduced])
        product = arithmetic.hmul(base,(2*prefactor[0],2*prefactor[1],0,0))
        assert all(x%2 == 0 for x in product)
        return finish(tuple(x//2 for x in product))

    # Recompute the cutoff for the remaining odd integer. Earlier stripping
    # removed a superset of its small 1-mod-4 prime factors.
    cutoff = reduced.bit_length()
    modulus = reduced
    for p in primes:
        if p <= cutoff and p%4 == 3 and modulus%p:
            modulus *= p
            work['modulus_prime_multiplications'] += 1
    work['random_modulus_bits'] = modulus.bit_length()
    arithmetic.note(modulus)
    small = [(p,pair) for p,pair in pairs.items() if p <= cutoff and p%4 == 1]
    while True:
        work['random_trials'] += 1
        x,y = rng.randrange(1,modulus+1),rng.randrange(1,modulus+1)
        squared = x*x+y*y
        r = (-squared)%modulus
        arithmetic.note(x,y,x*x,y*y,squared,r)
        if r%4 != 1:
            work['rejected_mod_four'] += 1
            continue
        if gcd(r,modulus) != 1:
            work['rejected_noncoprime'] += 1
            continue
        residual = r
        smooth_pair = (1,0)
        for p,pair in small:
            while True:
                work['smooth_trial_divisions'] += 1
                quotient,remainder = divmod(residual,p)
                if remainder:
                    break
                residual = quotient
                smooth_pair = arithmetic.gmul(smooth_pair,pair)
                work['smooth_factors_removed'] += 1
        assert residual%4 == 1
        if residual == 1:
            work['accepted_residual_one'] += 1
            residual_pair = (1,0)
        else:
            work['modular_sqrt_trials'] += 1
            u = rng.randrange(1,residual)
            s = pow(u,(residual-1)//4,residual)
            arithmetic.note(u,s,s*s,residual)
            if s*s%residual != residual-1:
                work['rejected_modular_sqrt'] += 1
                continue
            work['accepted_verified_modular_sqrt'] += 1
            residual_pair = arithmetic.ggcd((residual,0),(s,1))
            assert arithmetic.gnorm(residual_pair) == residual
        z,w = arithmetic.gmul(smooth_pair,residual_pair)
        assert z*z+w*w == r and gcd(z,w) == 1
        assert (x*x+y*y+z*z+w*w)%reduced == 0
        divisor = arithmetic.hright_gcd((2*reduced,0,0,0),(2*x,2*y,2*z,2*w))
        assert arithmetic.hnorm(divisor) == reduced
        base = arithmetic.integralize(divisor)
        product = arithmetic.hmul(tuple(2*t for t in base),(2*prefactor[0],2*prefactor[1],0,0))
        assert all(t%2 == 0 for t in product)
        return finish(tuple(t//2 for t in product))
