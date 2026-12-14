#!/usr/bin/env python3
"""Exact original first shell of the rank-32, three-omission split ideal.

Run with Python 3.9+ and --out native-split-mask-check.json. Only the Python
standard library is required. Coefficients are in ascending powers of zeta.
"""

import argparse
import hashlib
import json
import platform
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement
from math import gcd, isqrt, prod
from pathlib import Path
from time import perf_counter


N = 32
BASE = 60
P0 = 193
P = (BASE**N + 1) // P0
EXPONENTS = (1, 33, 5)


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def prove_primes():
    # Partial factorizations of n-1 suffice here. For every prime l|n, the
    # tests force each named distinct prime divisor q of n-1 to divide l-1.
    # Their product exceeds sqrt(n), excluding a composite n.
    records = [
        (58563910184207, 5, (569, 2742161)),
        (131417414453360509, 7, (58563910184207,)),
        (303887345829081187789987900693, 2, (131417414453360509,)),
        (P, 10, (303887345829081187789987900693,)),
    ]
    known = set()
    for n in (P0, 569, 2742161):
        require(all(n % k for k in range(2, isqrt(n) + 1)), "small prime proof")
        known.add(n)
    for n, witness, factors in records:
        f = prod(factors)
        require(set(factors) <= known and (n-1) % f == 0 and f*f > n, "Pocklington size")
        require(pow(witness, n-1, n) == 1, "Pocklington power")
        for q in factors:
            require(gcd(pow(witness, (n-1)//q, n)-1, n) == 1, "Pocklington gcd")
        known.add(n)
    return len(records)


def roots_at(prime):
    return [pow(BASE, pow(j, -1, 2*N), prime) for j in EXPONENTS]


def gaussian_prime():
    a, b = (P, 0), (-pow(BASE, N//2, P), 1)
    while b != (0, 0):
        norm = b[0]**2 + b[1]**2
        re = round(Fraction(a[0]*b[0] + a[1]*b[1], norm))
        im = round(Fraction(a[1]*b[0] - a[0]*b[1], norm))
        a, b = b, (a[0]-re*b[0]+im*b[1], a[1]-im*b[0]-re*b[1])
    while a[0] <= 0 or a[1] < 0:
        a = (-a[1], a[0])
    require(sum(c*c for c in a) == P, "Gaussian norm")
    return a


def term(power, coefficient):
    result = [0]*N
    sign = (-1)**((power//N) % 2)
    result[power % N] = sign*coefficient
    return result


def mul(left, right):
    result = [0]*N
    for j, a in enumerate(left):
        if not a:
            continue
        for k, b in enumerate(right):
            s = j+k
            result[s % N] += (-1 if s >= N else 1)*a*b
    return tuple(result)


def poly_eval(coeffs, root, prime):
    result = 0
    for a in reversed(coeffs):
        result = (result*root + a) % prime
    return result


def setup():
    require(BASE**N + 1 == P*P0 and P != P0, "split norm")
    for p in (P, P0):
        require(p % (2*N) == 1 and pow(BASE, N, p) == p-1, "order 64")
        require(len(set(roots_at(p))) == len(EXPONENTS), "distinct places")
    rp = roots_at(P)
    r0 = roots_at(P0)
    # All selected roots have the same restriction to Q(i). Two different
    # roots of the degree-16 field remain among the three omissions.
    half = {pow(BASE, i, P) for i in range(1, 2*N, 4)}
    selected = sorted(half - set(rp))
    require(set(rp) <= half and len(selected) == 13, "omitted Gaussian places")
    require(len({u*u % P for u in rp}) == len({u*u % P0 for u in r0}) == 2,
            "split into two degree-16 sites")
    re, im = gaussian_prime()
    pi = term(0, re)
    pi[N//2] = im
    require(all(poly_eval(pi, u, P) == 0 for u in half), "Gaussian half")
    forward = term(0, 1)
    numerator = pi
    divisor = (BASE**N + 1)**len(EXPONENTS)
    for j in EXPONENTS:
        factor = term(j, -1)
        factor[0] += BASE
        forward = mul(forward, factor)
        # (60-z^j)^(-1) = sum_{k=0}^{31} 60^(31-k) z^(jk) / (60^32+1).
        inv = [0]*N
        for k in range(N):
            power = j*k
            inv[power % N] += (-1 if power//N % 2 else 1)*BASE**(N-1-k)
        numerator = mul(numerator, inv)
    require(mul(forward, numerator) == tuple(c*divisor for c in pi), "inverse identity")
    for prime, omitted in ((P, rp), (P0, r0)):
        all_roots = {pow(BASE, j, prime) for j in range(1, 2*N, 2)}
        require({u for u in all_roots if poly_eval(forward, u, prime) == 0} == set(omitted),
                "places of F_D")
    # Each of the three principal factors has absolute field norm P*P0.
    # At P, F_D supplies the omissions and x supplies the other half-places,
    # so pi divides F_D*x for every original x. At P0 the three required
    # places divide F_D, and pi is a unit. This is forward containment in B_D.
    # The two full ideals have the same index, hence the transport is onto.
    require(Fraction((P*P0)**len(EXPONENTS), P**(N//2))*P**len(selected) == P0**len(r0),
            "transformed original index equals the three-check index")
    return r0, selected, pi, forward, numerator, divisor


def short_addresses(radius, columns):
    # Adjacent unit symbols are the two signs of a coordinate. Keep the
    # unique signed multiset for each integer vector with l1 <= radius.
    for length in range(radius+1):
        for address in combinations_with_replacement(range(2*N), length):
            if any(i//2 == j//2 and i != j for i, j in zip(address, address[1:])):
                continue
            residue = tuple(sum(columns[i][k] for i in address) % P0 for k in range(len(EXPONENTS)))
            yield address, residue


def meet(cap, addresses):
    start = perf_counter()
    left_radius, right_radius = cap//2, (cap+1)//2
    index = defaultdict(list)
    left = right = pairs = 0
    for address, residue in addresses:
        if len(address) <= left_radius:
            index[residue].append(address)
            left += 1
    hits = set()
    for a, residue in addresses:
        if len(a) > right_radius:
            continue
        right += 1
        for b in index.get(tuple(-r % P0 for r in residue), ()):
            pairs += 1
            word = [0]*N
            for j in a+b:
                word[j//2] += 1 if j % 2 == 0 else -1
            if 0 < sum(z*z for z in word) <= cap:
                hits.add(tuple(word))
    # Any integer word of q <= cap has l1 <= cap. Splitting its signed units
    # between the two budgets proves completeness, including nonternary words.
    return hits, dict(cap=cap, signed_addresses=[left, right], collision_pairs=pairs,
                      nonzero_by_squared_coefficient_norm=dict(sorted(Counter(
                          sum(a*a for a in y) for y in hits).items())),
                      seconds=round(perf_counter()-start, 6))


def lift(y, pi, forward, numerator, denominator, selected):
    quotients = [divmod(c, denominator) for c in mul(y, numerator)]
    require(all(not r for _, r in quotients), "original integrality")
    x = tuple(q for q, _ in quotients)
    require(mul(forward, x) == mul(pi, y), "forward check")
    require(all(poly_eval(x, root, P) == 0 for root in selected), "original membership")
    return x


def signed_orbit(x):
    result = []
    for _ in range(2*N):
        result.append(x)
        x = (-x[-1],) + x[:-1]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="output JSON, default stdout")
    args = parser.parse_args()
    start = perf_counter()
    proof_steps = prove_primes()
    roots, selected, pi, forward, numerator, divisor = setup()
    columns = [tuple(sign*pow(u, j, P0) % P0 for u in roots)
               for j in range(N) for sign in (1, -1)]
    address_start = perf_counter()
    addresses = list(short_addresses(3, columns))
    address_time = perf_counter()-address_start

    initial, search5 = meet(5, addresses)
    require(initial, "no incumbent through the declared cap five")
    literal = {y:lift(y, pi, forward, numerator, divisor, selected) for y in initial}
    grade = lambda x: sum(a*a for a in x)
    first_upper = min(map(grade, literal.values()))
    # |F_D|^2 <= 61^6 at every complex embedding, pi*bar(pi)=p.
    # Thus q(y) <= (61^6/p) q(x) on EVERY original word, including all ties.
    sharp_cap = Fraction((BASE+1)**6 * first_upper, P)
    crude_cap = Fraction(5*(BASE+1)**6, (BASE-1)**6)
    verify_cap = crude_cap.numerator//crude_cap.denominator
    require(initial and verify_cap == 6 and sharp_cap < crude_cap, "flatness cutoff")
    full, search6 = meet(verify_cap, addresses)
    require(initial <= full and len(EXPONENTS) == 3, "full coverage")
    for y in full:
        require(all(poly_eval(y, u, P0) == 0 for u in roots), "transformed membership")
        if y not in literal:
            literal[y] = lift(y, pi, forward, numerator, divisor, selected)
    minimum = min(map(grade, literal.values()))
    x_to_y = {x:y for y, x in literal.items() if grade(x) == minimum}
    require(len(set(literal.values())) == len(literal), "injective transport")
    left = set(x_to_y)
    orbit_reps = []
    while left:
        rep = min(left)
        orbit = set(signed_orbit(rep))
        require(len(orbit) == 2*N and orbit <= left, "whole signed rotation orbit")
        y = x_to_y[rep]
        orbit_reps.append(dict(original_coefficients=list(rep), transformed_nonzero_terms=[
            [j,c] for j,c in enumerate(y) if c]))
        left -= orbit
    digest = hashlib.sha256(json.dumps(sorted(x_to_y), separators=(",", ":")).encode()).hexdigest()
    result = dict(dimension=N, polynomial="z^32+1", squared_norm="sum of squared integer coefficients",
                  f="60-z", p=str(P), p_bits=P.bit_length(), p0=P0, proven_primes=True,
                  certified_large_prime_steps=proof_steps, automorphisms_z_to_z_power=EXPONENTS,
                  omitted_roots_mod_p=[str(r) for r in roots_at(P)], transformed_roots_mod_193=roots,
                  transformed_degree16_sites_mod_193=sorted({u*u % P0 for u in roots}),
                  selected_original_root_count=len(selected), transformed_ideal_index=P0**len(roots),
                  forward_containment_and_index_checked=True, gaussian_pi_real_imag=[pi[0], pi[N//2]],
                  distortion_upper=str(Fraction(61**6,59**6)), transformed_search=[search5, search6],
                  incumbent_physical_grade=str(first_upper), physical_squared_minimum=str(minimum),
                  exact_incumbent_transformed_cap=str(sharp_cap),
                  floor_incumbent_transformed_cap=sharp_cap.numerator//sharp_cap.denominator,
                  certified_flatness_only_cap=verify_cap, physically_repriced=len(literal),
                  physical_shell_size=len(x_to_y), physical_shell_orbits=len(orbit_reps),
                  shell_encoding="all 64 powers of z applied to each listed representative",
                  representatives=orbit_reps, sha256_sorted_physical_shell=digest,
                  address_generation_seconds=round(address_time,6), python=platform.python_version(),
                  machine=platform.machine(), total_seconds=round(perf_counter()-start,6))
    output = json.dumps(result, indent=2) + "\n"
    if args.out:
        args.out.write_text(output)
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
