"""Certify exact minima for 256 half-rate negacyclic check sets at p=40961.

Run python3 experiments/half_rate_fiber_flips.py; --mask 0xff prints a winning
normalized word for that mask. Requires a C++17 compiler and standard Python.
Bit i flips the pair over exponent 1+1024*i. Signed monomials are stored as
unreduced exponents modulo 8192, with X^4096=-1.
"""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import cache
from math import isqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

P, N, M, E = 40961, 4096, 512, 8
OMEGA, BETA = 243, 8091
EXPONENTS = tuple(sign*(1+2*M*i) % (2*N) for sign in (1, -1) for i in range(E))
ROOTS = tuple(pow(OMEGA, h, P) for h in EXPONENTS)


def finite_search():
    source = Path(__file__).with_suffix('.cpp')
    with TemporaryDirectory() as temporary:
        exe = Path(temporary) / 'fiber_flips'
        run(['c++', '-O3', '-std=c++17', str(source), '-o', str(exe)], check=True)
        output = run([str(exe)], text=True, capture_output=True, check=True).stdout
    seeds = []
    for row in output.splitlines():
        kind, *rest = row.split()
        items = [int(t) for t in rest]
        if kind == 'GAP':
            reps, tested, numerator, u, v = items
        elif kind == 'WORD':
            weight, mask, *terms = items
            assert len(terms)+1 == weight
            seeds.append((mask, (0, *terms)))
        elif kind == 'WORDS_CHECKED':
            triples, quartets = items
        else:
            raise ValueError(row)
    assert reps * 2*M == P-1 and tested * 2*M == P**2-1
    assert numerator == sum(center(u*pow(BETA,k,P) + v*pow(BETA,-k,P))**2 for k in range(M))
    assert numerator > 33*P**2
    assert triples == independent_triples()
    assert quartets == independent_quartets()
    return seeds, tested, numerator, (u,v), triples, quartets


def center(t):
    return (t + P//2) % P - P//2


def independent_triples():
    discrete_log = {pow(OMEGA, j, P): j for j in range(2*N)}
    oriented = set()
    for y,j in discrete_log.items():
        k = discrete_log.get((-1-y) % P)
        if k is not None and len({0, j%N, k%N}) == 3:
            oriented.add(tuple(sorted((j,k))))
    return len(oriented)


def independent_quartets():
    # For s != 0, the number of ordered b,c in <omega> with b+c=s depends
    # only on the multiplicative coset of s. Parametrize by z=b/c. Each
    # z != -1 gives precisely one solution at each s in (1+z)<omega>.
    h = {pow(OMEGA,k,P) for k in range(2*N)}
    pairs = Counter(pow(1+z,2*N,P) for z in h if z!=P-1)
    ordered = 0
    for a in h-{1,P-1}:
        s = (-1-a)%P
        bad = set()
        for b in (1,P-1,a,P-a):
            c = (s-b)%P
            if c in h:
                bad.update(((b,c),(c,b)))
        half = s*((P+1)//2)%P
        if half in h:
            bad.add((half,half))
        ordered += pairs[pow(s,2*N,P)]-len(bad)
    assert ordered%6==0
    return ordered//6


def zero_mask(terms):
    return sum(1 << i for i, root in enumerate(ROOTS)
               if sum(pow(root,k,P) for k in terms) % P == 0)


def signed_energy(terms):
    coefficients = Counter()
    for exponent in terms:
        k = exponent % (2*N)
        coefficients[k % N] += (1 if k<N else -1)
    return sum(v*v for v in coefficients.values())


def required_roots(mask):
    # Normalized ideal: a flipped originally checked prime moves to the
    # denominator; its inverse is the new positive-valuation check.
    return sum(1 << (i+E if EXPONENTS[i]<N else i)
               for i in range(E) if mask & (1 << i))


def exact_minima(seeds):
    # Every nontrivial denominator belongs to a pair of reciprocal fibers.
    # Inverse CRT on p*x gives an m-coordinate block whose residues have the
    # form u*beta^k+v*beta^(-k). The finite search excludes fractional x
    # throughout the ball below, reducing the remaining decision to integers.
    five = (0, E*65, -E*65, E*66, -E*66)
    assert signed_energy(five) == 5 and zero_mask(five) == (1 << (2*E))-1
    best = [five]*(1 << E)
    best[0] = (0,)
    required = [required_roots(i) for i in range(1 << E)]
    # All checks belong to the exponent subgroup <1+1024,-1>. Transporting
    # any checked root to omega permutes this entire subgroup.
    assert len(set(EXPONENTS)) == 2*E
    assert all(a*b%(2*N) in EXPONENTS for a in EXPONENTS for b in EXPONENTS)
    for raw_mask, terms in seeds:
        assert signed_energy(terms) == len(terms) and zero_mask(terms) == raw_mask
        for automorphism in EXPONENTS:
            image = tuple(k*automorphism%(2*N) for k in terms)
            mask = zero_mask(image)
            for j in range(1,1 << E):
                if required[j] & ~mask == 0 and len(image) < len(best[j]):
                    best[j] = image
    # Weights one and two cannot vanish at a primitive odd evaluation: a
    # signed binomial with distinct coefficient sites never cancels there.
    # Weight four also permits a doubled monomial, whose evaluation is nonzero.
    for j in range(1,1 << E):
        assert required[j] & ~zero_mask(best[j]) == 0
        if (j & 15)==0 or (j >> 4)==0:
            ternary = tuple((1 if j & 240 else -1)*k for k in (0,8*E,98*E))
            assert required[j] & ~zero_mask(ternary) == 0
            assert len(best[j]) == 3
    return best


def ntt_odd(coefficients):
    # Return f(omega^(2j+1)) in increasing order of j.
    a = [x*pow(OMEGA,i,P) % P for i,x in enumerate(coefficients)]
    j = 0
    for i in range(1,N):
        bit = N//2
        while j & bit:
            j ^= bit
            bit >>= 1
        j ^= bit
        if i<j:
            a[i],a[j] = a[j],a[i]
    size = 2
    while size<=N:
        delta = pow(OMEGA,2*N//size,P)
        for start in range(0,N,size):
            w = 1
            for left in range(start,start+size//2):
                right = left+size//2
                u,v = a[left],w*a[right]
                a[left],a[right] = (u+v)%P,(u-v)%P
                w = w*delta%P
        size *= 2
    return a


def jacobi_sum():
    discrete_log = {pow(OMEGA,j,P):j for j in range(2*N)}
    lift = [0]+[discrete_log[pow(t,(P-1)//(2*N),P)] for t in range(1,P)]
    coeff = [0]*N
    for t in range(2,P):
        exponent = (lift[t]+lift[(1-t)%P])%(2*N)
        coeff[exponent%N] += 1 if exponent<N else -1
    assert sum(v*v for v in coeff)==P
    # Kronecker substitution checks a*bar(a)=p over Z[X]/(X^n+1).
    # Each product coefficient is bounded by p by Cauchy-Schwarz. The
    # constant coefficient is p, so the balanced radix representation of
    # the difference from p is unique and has magnitude below radix^n+1.
    width = (2*P).bit_length()
    def pack(v):
        s = 0
        for x in reversed(v):
            s = (s << width)+x
        return s
    conjugate = [coeff[0]]+[-c for c in reversed(coeff[1:])]
    assert (pack(coeff)*pack(conjugate)-P) % ((1 << (width*N))+1) == 0
    values = ntt_odd(coeff)
    assert all((v==0)==(i<N//2) for i,v in enumerate(values))
    return coeff


def verify_physical_witnesses(best):
    multiplier = jacobi_sum()

    @cache
    def physical_zeros(terms):
        # Actual integral coefficient vector in the original check lattice.
        word = [0]*N
        for exponent in terms:
            for j, value in enumerate(multiplier):
                k = (j+exponent)%(2*N)
                word[k%N] += value if k<N else -value
        assert sum(x*x for x in word) == P*len(terms)
        return {2*j+1 for j,z in enumerate(ntt_odd(word)) if z==0}

    base = set(range(1,N,2))
    for mask, witness in enumerate(best):
        checked = base.copy()
        for i in range(E):
            if mask & (1 << i):
                pair = (EXPONENTS[i], EXPONENTS[i+E])
                old,new = sorted(pair)
                checked.remove(old)
                checked.add(new)
        assert len(checked)==N//2 and checked <= physical_zeros(witness)
    return physical_zeros.cache_info().currsize


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--mask',type=lambda s:int(s,0),choices=range(256),metavar='0..255')
    args = parser.parse_args()
    assert all(P%a for a in range(2,isqrt(P)+1))
    assert pow(OMEGA,N,P)==P-1 and pow(OMEGA,E,P)==BETA
    assert pow(BETA,M,P)==P-1 and len(set(ROOTS))==2*E
    assert all(pow(root,E,P)==pow(BETA,1 if i<E else -1,P) for i,root in enumerate(ROOTS))
    # The sign acquired under the top conductor involution is opposite.
    # The height test is the separate mathematical certificate that distinct
    # profiles (including the folded profile) have distinct ordinary classes.
    assert 7**(N//8) > 2**(N//8)*P**(2*E)
    for mask in range(1,1<<E):
        exponents = tuple(((-1 if i<E//2 else 1) if mask&(1<<i) else 0) for i in range(E))
        assert exponents[:E//2] != exponents[E//2:]
    seeds, tested, numerator, pair, triples, quartets = finite_search()
    best = exact_minima(seeds)
    physical = verify_physical_witnesses(best)
    counts = Counter(map(len,best))
    assert counts == {1:1,3:30,4:26,5:199}
    by_flips = defaultdict(Counter)
    for mask,word in enumerate(best):
        by_flips[mask.bit_count()][len(word)] += 1
    print(f"Nonintegral block: {tested:,} rotation classes; minimum {numerator}/{P**2} "
          f"at (u,v)={pair}")
    print(f"At omega: {triples:,} signed ternaries, {quartets:,} signed quaternaries; "
          f"{len(seeds)} distinct weight/zero patterns")
    print("flips | minimum/p = 1   3   4   5")
    for size in range(E+1):
        print(f"{size:5} | "+ " ".join(f"{by_flips[size][w]:3}" for w in (1,3,4,5)))
    print(f"All 256 original check sets verified by NTT using {physical} distinct winning "
          "Jacobi products; 255 nonempty profiles pass the height/indecomposability test")
    if args.mask is not None:
        print(f"mask {args.mask:#04x}: q={P*len(best[args.mask])}; exponents={best[args.mask]}")


if __name__=='__main__':
    main()
