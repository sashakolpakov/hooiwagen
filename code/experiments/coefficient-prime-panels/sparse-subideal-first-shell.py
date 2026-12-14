#!/usr/bin/env python3
"""Find and certify the 207-bit prime-ideal shell from p and its evaluation root.

Run with --out sparse-subideal-first-shell.json. Uses Python's standard library.
The signed two-tail search knows neither the scalar nor the successful taps.
"""

import argparse
import json
import platform
from fractions import Fraction
from itertools import combinations_with_replacement
from math import gcd, isqrt, prod
from pathlib import Path
from time import perf_counter


N = 32
PRIME = 133423976978503142656275935640825730309339438954775465377149569
ROOT = 63305934923946423469167400460448429539157271959446555479216890
C = Fraction(21, 20)


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def prove_prime(p):
    # For each prime l|m the gcd and Fermat tests force every named prime
    # q to divide l-1. Their product exceeds sqrt(m), proving primality.
    steps = [
        (425991065791, 7, (2778263,)),
        (1145863996067763499, 2, (425991065791,)),
        (142087135512402673877, 2, (1145863996067763499,)),
        (20942315259811113164469050051, 6, (142087135512402673877,)),
        (19235122271, 7, (21137497,)),
        (p, 3, (19235122271, 20942315259811113164469050051)),
    ]
    known = set()
    for small in (2778263, 21137497):
        check(all(small % k for k in range(2, isqrt(small)+1)), "trial division")
        known.add(small)
    for m, witness, factors in steps:
        f = prod(factors)
        check(set(factors) <= known and (m-1) % f == 0 and f*f > m, "certificate factors")
        check(pow(witness, m-1, m) == 1, "Fermat power")
        check(all(gcd(pow(witness, (m-1)//q, m)-1, m) == 1 for q in factors), "gcd")
        known.add(m)
    return len(steps)


def negacyclic_square(v):
    n = len(v)
    answer = [0]*n
    for j, a in enumerate(v):
        for k, b in enumerate(v):
            answer[(j+k) % n] += (1 if j+k < n else -1)*a*b
    return answer


def field_norm(v):
    # Norm down x -> -x: (e(x^2)+x o(x^2))(e(x^2)-x o(x^2)).
    while len(v) > 1:
        e, o = negacyclic_square(v[::2]), negacyclic_square(v[1::2])
        v = [e[0]+o[-1]] + [e[j]-o[j-1] for j in range(1, len(e))]
    return v[0]


def ceil_nth_root(x, n):
    lo, hi = 0, 1 << ((x.bit_length()+n-1)//n)
    while hi-lo > 1:
        mid = (hi+lo)//2
        if mid**n < x:
            lo = mid
        else:
            hi = mid
    return hi


def evaluate(v, r, p):
    value = 0
    for c in reversed(v):
        value = (value*r+c) % p
    return value


def sparse_search(p, r):
    start = perf_counter()
    tail_height = 2
    # The fixed guard implies M < 2^(n/4), while M*p >= (|a|-k)^n.
    outer = ceil_nth_root((1 << (N//4))*p, N)
    alphabet = [(i, sign, sign*pow(r, i, p)) for i in range(1, N) for sign in (-1, 1)]
    candidates = []
    tails = amplitude_hits = 0
    for k in range(tail_height + 1):
        for terms in combinations_with_replacement(alphabet, k):
            if k == 2 and terms[0][0] == terms[1][0] and terms[0][1] != terms[1][1]:
                continue
            tails += 1
            residue = (-sum(value for _, _, value in terms)) % p
            upper = outer+k
            lower_t = -((upper+residue)//p)
            upper_t = (upper-residue)//p
            for t in range(lower_t, upper_t+1):
                a = residue + t*p
                if abs(a) <= k:
                    continue
                amplitude_hits += 1
                f = [0]*N
                f[0] = a
                for j, sign, _ in terms:
                    f[j] += sign
                score = sum(x*x for x in f)
                b_upper = Fraction(score, (abs(a)-k)**2)
                if b_upper > C:
                    continue
                check(evaluate(f, r, p) == 0, "original ideal membership")
                norm = field_norm(f)
                index, rem = divmod(norm, p)
                check(index > 0 and rem == 0, "principal subideal index")
                if index**(4*C.numerator) < 1 << (N*C.denominator):
                    candidates.append((tuple(f), index, norm, b_upper, score))
    check(candidates, "no passing sparse word")
    generator, index, norm, b_upper, score = max(candidates)
    orbit = set()
    v = generator
    for _ in range(2*N):
        check(evaluate(v, r, p) == 0 and sum(z*z for z in v) == score, "orbit replay")
        orbit.add(v)
        v = (-v[-1],) + v[:-1]
    check(len(orbit) == 2*N and all(f in orbit for f, *_ in candidates), "rotation shell")
    return dict(nonconstant_signed_unit_budget=tail_height, tail_multisets=tails,
                amplitude_root_bound=outer, amplitude_candidates=amplitude_hits,
                certified_sparse_candidates=len(candidates), field_norm=str(norm),
                residual_index=index, verified_distortion_upper=str(b_upper),
                guard_constant=str(C), exact_guard="M^(4*num(C)) < 2^(n*den(C))",
                generator_nonzero_coefficients=[[i,x] for i,x in enumerate(generator) if x],
                original_squared_minimum=score, complete_shell_size=len(orbit),
                shell_description="all zeta^j times the generator, 0 <= j < 64",
                seconds=round(perf_counter()-start, 6))


def dot(u, v):
    return u[0]*v[0]+u[1]*v[1]


def gauss(a, b):
    while True:
        if dot(b,b) < dot(a,a):
            a, b = b, a
        k = round(Fraction(dot(a,b), dot(a,a)))
        if not k:
            return a, b
        b = (b[0]-k*a[0], b[1]-k*a[1])


def binomial_comparator(p, r):
    start = perf_counter()
    best = None
    visited = 0
    for j in range(1, N):
        a, b = gauss((p,0), (-pow(r,j,p),1))
        lam = dot(a,a)
        radius_sq = 2*lam
        determinant = abs(a[0]*b[1]-a[1]*b[0])
        check(determinant == p, "binary section determinant")
        limit = isqrt(lam*radius_sq)//determinant
        exponent = N//gcd(N,j)
        for t in range(-limit, limit+1):
            shift = dot(a,b)*t
            delta = isqrt(lam*radius_sq-(determinant*t)**2)
            for k in range(-((shift+delta)//lam), (delta-shift)//lam + 1):
                x, y = k*a[0]+t*b[0], k*a[1]+t*b[1]
                if not (x or y):
                    continue
                check(x*x+y*y <= radius_sq and (x+y*pow(r,j,p)) % p == 0,
                      "binomial comparator candidate")
                visited += 1
                norm = (abs(x)**exponent+abs(y)**exponent)**(N//exponent)
                index, rem = divmod(norm,p)
                check(not rem, "binomial index divisibility")
                if best is None or index < best[0]:
                    best = (index, j, x, y)
    index, j, x, y = best
    return dict(positions=N-1, nonzero_planar_disk_points=visited,
                minimum_index=str(index), minimum_index_bits=index.bit_length(),
                one_binomial_nonzero_coefficients=[[0,x],[j,y]],
                seconds=round(perf_counter()-start, 6))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    start = perf_counter()
    prime_steps = prove_prime(PRIME)
    check(pow(ROOT, N, PRIME) == PRIME-1, "evaluation element has order 64")
    prime_seconds = perf_counter()-start
    result = dict(dimension=N, defining_polynomial="X^32+1", prime=str(PRIME),
                  prime_bits=PRIME.bit_length(), evaluation_root=str(ROOT),
                  prime_proof_steps=prime_steps, prime_and_root_seconds=round(prime_seconds,6),
                  sparse_acquisition=sparse_search(PRIME, ROOT),
                  binomial_index_comparator=binomial_comparator(PRIME, ROOT),
                  python=platform.python_version(), machine=platform.machine(),
                  total_seconds=round(perf_counter()-start,6))
    output = json.dumps(result, indent=2)+"\n"
    if args.out:
        args.out.write_text(output)
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
