"""Deterministic CRT learning of a heavy packed-score shell on a scaled graph.

The common physical scale gives a large numerical search threshold; it could
also be divided out on this fixture. All histogram passes use one small-prime
counter and a nonzero-free-part flag, independently at every prime.
"""
from collections import Counter, defaultdict
from itertools import product
from math import isqrt, prod

from flint import fmpz_mat, fmpz_poly
from sympy import prime, primerange


Q = 8
SCALE = 2**29 + 1
SCALE2 = SCALE * SCALE
RADIX = 2**80 + 13
RAW_H = ((1, -9), (9, 1))
REDUCED_H = ((1, -1), (1, 1))
# A = r0 + RADIX*r1, with r=e-REDUCED_H*x.
PACK = (-1 - RADIX, 1 - RADIX, 1, RADIX)
INPUT_X = (1, 1)
DELTA_DEN = 36


def norm(word):
    return sum(z*z for z in word)


def apply(h, x):
    return tuple(sum(c*z for c,z in zip(row,x)) for row in h)


def fill(x):
    return tuple((v + Q//2) % Q - Q//2 for v in apply(RAW_H, x))


def score(digits):
    return SCALE2 * (norm(digits) + 8*sum(c*d for c,d in zip(PACK,digits)))


def histogram(modulus, box, work):
    # All intervals in this small physical chart are shorter than the primes
    # except for the first prime. Multiplicities can always be read modulo ell.
    table = {(0, False): 1}
    for i, ((lo,hi),coeff) in enumerate(zip(box,PACK)):
        changes = Counter()
        for t in range(min(modulus, hi-lo+1)):
            v = lo+t
            count = 1+(hi-v)//modulus
            change = (SCALE2 * (v*v+8*coeff*v)) % modulus
            if i < 2 and lo <= 0 <= hi and v % modulus == 0:
                changes[change,False] += 1
                if count>1:
                    changes[change,True] += count-1
            else:
                changes[change, i < 2] += count
        nxt = defaultdict(int)
        for (s,seen),weight in table.items():
            for (c,nonzero),multiplicity in changes.items():
                nxt[(s+c)%modulus,seen or nonzero] += multiplicity*weight
        work["counter_transitions"] += len(changes)*len(table)
        table = nxt
    return {s:count for (s,seen),count in table.items() if seen}


def lists_poly(residues, p):
    poly = [1]
    for r in residues:
        coeff = [0]*(len(poly)+1)
        for i,a in enumerate(poly):
            coeff[i] -= r*a
            coeff[i+1] += a
        poly = [c%p for c in coeff]
    return poly


def enough(modulus, slots, cap):
    degree = 2*slots
    dim = degree+1
    # sqrt(dim)*2^(degree/4)*det(weighted_basis)^(1/dim) < modulus
    return (modulus**(4*(dim-slots))
            > dim**(2*dim)*2**(degree*dim)*cap**(2*degree*dim))


def reconstruct(lists, cap):
    # All lists used by interpolation have the same size. Nonempty ambiguous
    # lists are preferred to exhibit a reconstruction with genuinely competing bins.
    groups = defaultdict(list)
    for p,residues in lists:
        if 2 <= len(residues) < p:
            groups[len(residues)].append((p,residues))
    for slots, group in sorted(groups.items()):
        if enough(prod(p for p,_ in group),slots,cap):
            break
    else:
        raise AssertionError("fixture lacks sufficient equal-size lists")
    combined, modulus, readings = [0]*slots, 1, 0
    for p,residues in group:
        local = lists_poly(residues,p)
        inv = pow(modulus,-1,p)
        combined = [x + modulus*((y-x)*inv % p) for x,y in zip(combined,local)]
        modulus *= p
        readings += 1
        if enough(modulus,slots,cap):
            break
    combined = [(x+modulus//2)%modulus-modulus//2 for x in combined]+[1]
    degree = 2*slots
    dim = degree+1
    # CRT gives a monic D mod modulus. All vanishing polynomials have a
    # basis modulus*X^j (j<slots) and D*X^j (j<=degree-slots).
    basis = []
    scale = [cap**j for j in range(dim)]
    for i in range(slots):
        row = [0]*dim
        row[i] = modulus*scale[i]
        basis.append(row)
    for j in range(dim-slots):
        row = [0]*dim
        for i,val in enumerate(combined):
            row[j+i] = val*scale[j+i]
        basis.append(row)
    mat = fmpz_mat(basis)
    assert abs(int(mat.det())) == modulus**slots * cap**(degree*dim//2)
    reduced = mat.lll(delta=.99,eta=.51)
    row = min(reduced.tolist(),key=lambda v:sum(x*x for x in v))
    coeff = [int(x)//s for x,s in zip(row,scale)]
    assert all(a*s==x for a,s,x in zip(coeff,scale,row))
    assert dim * sum(x*x for x in row) < modulus**2
    f = fmpz_poly(coeff)
    assert f
    candidates = sorted(int(x) for x,_ in f.roots()
                        if 1 <= x <= cap and all(int(x)%p in bins for p,bins in lists))
    return candidates, slots, readings, modulus.bit_length(), f.degree()


def run():
    incumbent = SCALE2*(norm(INPUT_X)+norm(fill(INPUT_X)))
    cap = incumbent//2
    rad = isqrt(cap//SCALE2)
    box = ((-rad,rad),)*4
    assert rad == 1 and 3*rad < Q
    size = ((2*rad+1)**2-1)*(2*rad+1)**2
    # Through cap, x,e lie in this box. The reduced congruences have zero
    # wraps, since |e_j-(REDUCED_H*x)_j| <=3*rad<Q. The raw graph still wraps.
    ordinary_max = 4*rad*rad*SCALE2
    assert 8*SCALE2 > max(ordinary_max,cap)
    smax = ordinary_max+8*SCALE2*rad*sum(abs(c) for c in PACK)
    divisor_count_bound = (smax+cap).bit_length()-1
    number_primes = DELTA_DEN*divisor_count_bound+1
    primes = list(primerange(2,int(prime(number_primes))+1))
    assert len(primes)==number_primes
    work = Counter()
    lists, root_hist = [], []
    for p in primes:
        hist = histogram(p,box,work)
        assert sum(hist.values())==size
        bins = {s for s,n in hist.items() if DELTA_DEN*n>=size}
        assert 0 < len(bins) <= DELTA_DEN
        root_hist.append(hist)
        lists.append((p,bins))
    candidates, slots, used, period_bits, poly_degree = reconstruct(lists,cap)
    # Use integer numerators throughout. Each false score agrees with at
    # most b distinct primes, so each terminal positive contribution is exact.
    def numerator(domains,a):
        total = 0
        for p in primes:
            hist = histogram(p,domains,work)
            total += hist.get(a%p,0)
        full = prod(hi-lo+1 for lo,hi in domains)
        all_zero = (prod(hi-lo+1 for lo,hi in domains[2:])
                    if all(lo<=0<=hi for lo,hi in domains[:2]) else 0)
        return total-divisor_count_bound*(full-all_zero)
    found = []
    for a in candidates:
        root_value = sum(h.get(a%p,0) for h,p in zip(root_hist,primes))-divisor_count_bound*size
        if root_value<=0:
            continue
        domains = list(box)
        value, queries = root_value,0
        for i,(lo,hi) in enumerate(domains):
            while lo<hi:
                mid = (lo+hi)//2
                child = list(domains)
                child[i] = lo,mid
                left = numerator(tuple(child),a)
                queries += 1
                if left>0:
                    hi,value = mid,left
                else:
                    lo,value = mid+1,value-left
                domains[i] = lo,hi
        digits = tuple(lo for lo,hi in domains)
        x,e = digits[:2],digits[2:]
        assert any(x) and score(digits)==a and e==fill(x)
        assert value==number_primes-divisor_count_bound
        found.append((a,x,e,root_value,queries))
    # Only now enumerate the independent box and physical low shell.
    actual = Counter(score(d) for d in product(range(-rad,rad+1),repeat=4) if any(d[:2]))
    for p, hist in zip(primes,root_hist):
        direct_hist = Counter()
        for value,count in actual.items():
            direct_hist[value%p] += count
        assert direct_hist == hist
    heavy = sorted(s for s,n in actual.items() if 1<=s<=cap and DELTA_DEN*n>=size)
    assert candidates==heavy and len(found)==1
    a,x,e,root_value,queries = found[0]
    raw_carry = tuple((y-z)//Q for y,z in zip(e,apply(RAW_H,x)))
    assert all(y-z-Q*w==0 for y,z,w in zip(e,apply(RAW_H,x),raw_carry))
    assert e==apply(REDUCED_H,x)
    direct = [SCALE2*(norm(u)+norm(fill(u))) for u in product(range(-rad,rad+1),repeat=2)
              if any(u)]
    assert min(direct)==a
    assert root_value>=number_primes*actual[a]-divisor_count_bound*size>0
    print(f"incumbent={incumbent} cap={cap} cap_bits={cap.bit_length()} "
          f"score_bound_bits={smax.bit_length()} trials={size} delta=1/{DELTA_DEN} "
          f"divisor_bound={divisor_count_bound} primes={number_primes} "
          f"last_prime={primes[-1]} crt_list_size={slots} crt_primes={used} "
          f"crt_period_bits={period_bits} interpolant_degree={poly_degree} "
          f"candidates={candidates} signed_root_numerator={root_value} "
          f"prefix_queries={queries} counter_transitions={work['counter_transitions']} "
          f"x={x} e={e} raw_carry={raw_carry} shell_mass={actual[a]}/{size}")


if __name__ == "__main__":
    run()
