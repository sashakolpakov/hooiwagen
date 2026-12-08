"""Integer certificates for the nonfree sparse-profile example."""
from collections import defaultdict
from fractions import Fraction
from math import isqrt
from full_degree_phase_pair import BAND, cluster_certificate, gram_certificate

DEGREE = 512
PRIME = 12289


def geometric_mean_bound():
    h = {i: BAND[abs(i)] for i in range(-10, 11)}
    for _ in range(3):
        doubled = defaultdict(int)
        for i,a in h.items():
            for j,b in h.items():
                doubled[i+j] += a*b*(-1 if j%2 else 1)
        assert all(value == 0 for j,value in doubled.items() if j%2)
        h = {j//2: value for j,value in doubled.items() if value}
    assert h[0] == 1275697204357 and h[0] < 33**8
    return h[0]


def fractional_cosets():
    assert all(PRIME % d for d in range(2,isqrt(PRIME)+1))
    assert (PRIME-1) % (2*DEGREE) == 0
    root = next(a for a in range(2, PRIME) if pow(a,DEGREE,PRIME) == PRIME-1)
    # A centered lift of each multiple of the reciprocal-root eigenvector
    # minimizes coefficient norm in its coset. Rotation preserves the cost,
    # so one coset per orbit of nonzero residues suffices.
    powers = [pow(root,-j,PRIME) for j in range(DEGREE)]
    unseen = set(range(1,PRIME))
    counts = defaultdict(int)
    while unseen:
        k = min(unseen)
        orbit = {k*v % PRIME for v in powers} | {-k*v % PRIME for v in powers}
        assert len(orbit)==2*DEGREE and orbit <= unseen
        unseen.difference_update(orbit)
        centered = [((k*x+PRIME//2)%PRIME) - PRIME//2 for x in powers]
        counts[Fraction(sum(x*x for x in centered),PRIME**2)] += len(orbit)
    assert sum(counts.values()) == PRIME-1 and min(counts)>6
    return root, min(counts), len(counts)


def two_prime_count():
    degree = 1024
    primes = (12289,40961)
    roots = []
    for prime in primes:
        assert all(prime % d for d in range(2,isqrt(prime)+1))
        root = next(a for a in range(2,prime) if pow(a,degree,prime)==prime-1)
        roots.append(root)
        # Check that the metric ideal is coprime to each split rational prime.
        for exponent in range(1,2*degree,2):
            z = pow(root,exponent,prime)
            assert sum(BAND[abs(j)]*pow(z,j,prime) for j in range(-10,11)) % prime
    index = primes[0]*primes[1]
    assert index**25 <= 2**degree
    # Pair each oriented choice with its simultaneous conjugate. Odd
    # exponents index the split primes and negation gives conjugation.
    count = sum((a,b) < (2*degree-a,2*degree-b)
                for a in range(1,2*degree,2) for b in range(1,2*degree,2))
    assert count == degree**2//2
    return roots,index,63*index,count


if __name__ == '__main__':
    gram_certificate()
    assert cluster_certificate()[1] == [67,66,63,76]
    assert PRIME < 2**14 and 24*14 < DEGREE
    print('Constant coefficient after three norm steps:', geometric_mean_bound())
    print('Primitive root, least fractional norm, distinct costs:', fractional_cosets())
    print('Shortest squared length, shell size in degree 512:',63*PRIME**2,4*DEGREE)
    print('Degree 1024: roots, index, primitive minimum, ordinary classes:', two_prime_count())
