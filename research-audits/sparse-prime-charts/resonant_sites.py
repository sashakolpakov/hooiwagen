"""Exhaustive signed primitive resonances in degrees 4 through 256.

Fix eta=1/2 for every D comparison. Determinant/resultant factoring and
modular polynomial gcd/factorization are independent calculations.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import gcd, isqrt, prod
from flint import fmpz, fmpz_poly, fmpz_mod_poly_ctx

DEGREES = (4, 8, 16, 32, 64, 128, 256)
RELATIONS = sorted((max(abs(u), abs(v), abs(u + v)), u, v)
                   for u in range(-8, 9) for v in range(-8, 9)
                   if (u or v) and max(abs(u), abs(v), abs(u + v)) <= 8)


@lru_cache(None)
def rational_factorization(norm):
    factors = tuple((int(p), int(e)) for p, e in fmpz(norm).factor())
    assert prod(p**e for p, e in factors) == norm
    assert all(fmpz(p).is_prime() and p % 2 for p, _ in factors)
    return factors


@lru_cache(None)
def local_ring(p, n):
    ctx = fmpz_mod_poly_ctx(p)
    return ctx, ctx.gen()**n + 1


def check_case(n, a, b, s, t, radius):
    co = [0] * (b + 1)
    co[0], co[a], co[b] = 1, s, t
    f = fmpz_poly(co)
    norm = abs(int((fmpz_poly([1] + [0] * (n - 1) + [1])).resultant(f)))
    fac = rational_factorization(norm)
    cut = isqrt(n**3)
    small_D = all_D = 1
    sites = []
    for p, exp in fac:
        ctx, phi = local_ring(p, n)
        common = ctx(co).gcd(phi)
        degrees = tuple(sorted(g.degree() for g, e in common.factor()[1]))
        assert common.degree() == sum(degrees) and 0 < sum(degrees) <= radius <= 8
        assert pow(p, 2, 2*n) == 1
        residue_degree = 1 if p % (2*n) == 1 else 2
        assert all(d == residue_degree for d in degrees)
        assert exp >= sum(degrees) and exp % residue_degree == 0
        all_D *= p**sum(degrees)
        if p <= cut:
            small_D *= p**sum(degrees)
        sites.append((p, exp, degrees))
    assert norm % all_D == 0 and all_D % small_D == 0
    return norm, small_D, all_D, sites


def examine_degree(n):
    histogram = Counter()
    total = nonunit = comparisons = nonsplit = passed = 0
    max_example = max_small = max_all = max_across = None
    first_nonsplit = None
    for a, b in combinations(range(1, n), 2):
        if gcd(gcd(a,b),n) != 1:
            continue
        resonance = next((r for r in RELATIONS if (r[1]*a+r[2]*b) % n == 0), None)
        if resonance is None:
            continue
        for s, t in product((-1,1), repeat=2):
            total += 1
            norm, small_D, all_D, sites = check_case(n,a,b,s,t,resonance[0])
            nonunit += norm > 1
            passed += 2**n * small_D**2 <= 3**n
            exemplar = (n,a,b,s,t)
            aggregate_roots = sum(sum(ds) for _, _, ds in sites)
            if max_across is None or aggregate_roots > max_across[0]:
                max_across = (aggregate_roots, exemplar, small_D, all_D, sites)
            if max_small is None or small_D > max_small[0]:
                max_small = (small_D, all_D, norm, exemplar)
            if max_all is None or all_D > max_all[0]:
                max_all = (all_D, small_D, norm, exemplar)
            for p, exp, degrees in sites:
                roots = sum(degrees)
                histogram[roots] += 1
                comparisons += 1
                nonsplit += degrees[0] != 1
                if degrees[0] != 1 and first_nonsplit is None:
                    first_nonsplit = (exemplar, p, exp, degrees)
                if max_example is None or roots > max_example[0]:
                    max_example = (roots, exemplar, p, exp, degrees)
    print(f"n={n} cutoff={isqrt(n**3)} probes={total} nonunits={nonunit} "
          f"prime_tests={comparisons} nonsplit_tests={nonsplit} "
          f"geometric_roots_hist={dict(sorted(histogram.items()))} D_gate_count={passed}")
    print(f"  max_geometric={max_example} max_Dsmall[small,all,Nf,probe]={max_small} "
          f"max_Dall[all,small,Nf,probe]={max_all}")
    print(f"  maximum_geometric_roots_accumulated_across_all_primes={max_across}")
    if first_nonsplit:
        print("  first_nonsplit=", first_nonsplit)
    return max_example, total, comparisons, nonsplit


def large_quadratic():
    # A degree-two recurrence suffices to check every possible small rational
    # prime, without factoring the full high-bit Lucas resultant.
    n = 1 << 16
    cut = isqrt(n**3)
    m = 2*n
    residues = (1,n-1,n+1,m-1)
    primes = sorted(p for r in residues for p in range(r, cut+1, m)
                    if p > 2 and fmpz(p).is_prime())
    eligible_sites = sum(n if p % m == 1 else n//2 for p in primes)
    # For f=1+X-X^2, X^2=X+1. Since 4|n, the resultant absolute
    # value is L_(n/2)^2, with L_1=1 and L_2=3, L_(2k)=L_k^2-2 (k even).
    lucas = 3
    k = 2
    while k < n//2:
        lucas = lucas**2-2
        k *= 2
    small_D = 1
    hits = []
    for p in primes:
        ctx = fmpz_mod_poly_ctx(p)
        x = ctx.gen()
        f = x**2-x-1
        common = (x.pow_mod(n, f)+1).gcd(f)
        assert bool(lucas % p == 0) == (common.degree() > 0)
        if common.degree():
            degrees = tuple(sorted(g.degree() for g, e in common.factor()[1]))
            assert sum(degrees) <= 2 and common.degree() == sum(degrees)
            hits.append((p, degrees))
            small_D *= p**sum(degrees)
    print(f"large n={n} f=1+X-X^2 cutoff={cut} eligible_residue_primes={len(primes)} "
          f"eligible_prime_ideals={eligible_sites} actual_small_sites={hits} ND={small_D} norm_bits={(lucas**2).bit_length()} "
          f"D_gate={2**n*small_D**2 <= 3**n}")


def primitivity_boundary():
    ctx = fmpz_mod_poly_ctx(257)
    x = ctx.gen()
    f = 1-x-x**26
    h = f.gcd(x**128+1)
    assert h == (x+20)*(x+214)*(x+238)
    # Substitute X^512 in a Bezout identity for those two base polynomials.
    # This gives exactly h(X^512) as the new gcd, since x^512 is monic.
    # An independent direct modular computation confirms its full degree.
    inflated = (1-x**512-x**(26*512)).gcd(x**65536+1)
    assert inflated == (x**512+20)*(x**512+214)*(x**512+238)
    assert inflated.degree() == 1536 and inflated.gcd(inflated.derivative()).degree() == 0
    assert pow(257,512,2*65536) == 1 and pow(257,256,2*65536) != 1
    print("without primitivity: n=65536 p=257 exponent_gcd=512 "
          "geometric_roots=1536 prime_sites=3 residue_degree=512")


if __name__ == "__main__":
    data = [examine_degree(n) for n in DEGREES]
    maximal = max(row[0][0] for row in data)
    print("combined_probes=",sum(row[1] for row in data),
          "combined_prime_tests=",sum(row[2] for row in data),
          "combined_nonsplit_tests=",sum(row[3] for row in data),
          "largest_geometric_root_count=",maximal)
    # An exceptional trinomial which really violates the generic norm bound.
    print("quadratic_n64=(norm,NDsmall,NDall, prime multiplicities and degrees)",
          check_case(64,1,2,1,-1,2))
    large_quadratic()
    primitivity_boundary()
