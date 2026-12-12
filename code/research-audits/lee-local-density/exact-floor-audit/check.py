"""Independent MITM through squared coefficient norm three on a fixed coset."""
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, product
from math import comb, isqrt
from pathlib import Path
from time import monotonic
import json
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
N = 128
P = 257
W = 3
TARGET = (40, 137)
OLD_FOUR = ((100, 101, 103, 125), (1, 53, 74, 108),
            (0, 81, 101, 112), (0, 1, 2, 3))


def frozen_files():
    files = [HERE/'PROTOCOL.md', HERE/'check.py', ROOT/'experiments/dense_odd_syndrome_cosets.py']
    return {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in files}


def horner(x, w):
    value = 0
    for coeff in reversed(x):
        value = (value*w+coeff) % P
    return value


def audit():
    started = monotonic()
    assert all(P % d for d in range(2, isqrt(P)+1))
    assert pow(W, 2*N, P) == 1 and pow(W,N,P) == P-1
    roots = (W, pow(W,3,P))
    zero = (0,)*N
    shells = [set() for _ in range(4)]
    counts = Counter(dict.fromkeys(('zero_checks', 'single_checks', 'single_hits', 'pair_checks', 'pair_hits',
                                    'unit_lookups', 'empty_lookups', 'raw_matching_compositions',
                                    'overlapping_supports', 'recombination_energy_rejects',
                                    'repeated_recombinations', 'new_vectors_from_joins'), 0))

    def record(terms):
        x = [0]*N
        for i,s in terms:
            x[i] += s
        vec = tuple(x)
        assert tuple(horner(vec, w) for w in roots) == TARGET
        q = sum(a*a for a in vec)
        if q <= 3:
            new = vec not in shells[q]
            shells[q].add(vec)
            return q, new
        return q, False

    if tuple(horner(zero, w) for w in roots) == TARGET:
        record([])
    counts['zero_checks'] += 1

    units = []
    for i,s in product(range(N), (-1,1)):
        syn = tuple(s*pow(w,i,P) % P for w in roots)
        units.append((i,s,syn))
        counts['single_checks'] += 1
        if syn == TARGET:
            counts['single_hits'] += 1
            record([(i,s)])

    pairs = defaultdict(list)
    for (i,s,a),(j,t,b) in combinations(units,2):
        if i == j:
            continue
        syn = ((a[0]+b[0])%P, (a[1]+b[1])%P)
        terms = ((i,s),(j,t))
        pairs[syn].append(terms)
        counts['pair_checks'] += 1
        if syn == TARGET:
            counts['pair_hits'] += 1
            record(terms)
    assert counts['pair_checks'] == 4*comb(N,2)
    for i,s,(a,b) in units:
        bucket = pairs.get(((TARGET[0]-a)%P, (TARGET[1]-b)%P), ())
        counts['unit_lookups'] += 1
        counts['empty_lookups'] += not bucket
        for pair in bucket:
            counts['raw_matching_compositions'] += 1
            counts['overlapping_supports'] += any(j==i for j,t in pair)
            q,new = record(((i,s),*pair))
            if q>3:
                counts['recombination_energy_rejects'] += 1
            elif new:
                counts['new_vectors_from_joins'] += 1
            else:
                counts['repeated_recombinations'] += 1

    upper_witnesses = []
    for indices in OLD_FOUR:
        x = tuple(int(i in indices) for i in range(N))
        assert sum(a*a for a in x) == 4
        assert tuple(horner(x, w) for w in roots) == TARGET
        upper_witnesses.append(indices)
    mu = next((i for i,S in enumerate(shells) if S), 4)
    words = sorted(shells[mu]) if mu <= 3 else []
    sign_patterns = Counter((x[0],x[1]) for x in words)
    output = dict(n=N,p=P,omega=W,evaluations=roots,target=TARGET,counts=counts,
                  distinct_pair_syndromes=len(pairs),
                  represented_ball_cardinality=1+sum(2**j*comb(N,j) for j in range(1,4)),
                  counts_by_squared_norm_0_to_3=[len(S) for S in shells],
                  squared_minimum=mu,first_shell_complete=(mu <= 3),
                  full_words_through_3=[sorted(S) for S in shells],
                  binary_minima_verified=sum(all(a in (0,1) for a in x) for x in words),
                  closest_word_coordinate_0_1_counts=[dict(pattern=z,count=k) for z,k in sorted(sign_patterns.items())],
                  four_named_upper_witnesses_checked=upper_witnesses,
                  original_binary_weight_four_count=169, original_count_reenumerated=False,
                  seconds=monotonic()-started)
    return output


if __name__ == '__main__':
    if sys.argv[1:] == ['freeze']:
        with (HERE/'manifest.json').open('x') as f:
            json.dump(frozen_files(),f,indent=2)
    elif sys.argv[1:] == ['run']:
        assert frozen_files() == json.loads((HERE/'manifest.json').read_text())
        result = audit()
        with (HERE/'results.json').open('x') as f:
            json.dump(result,f,indent=2)
        print(json.dumps({k:v for k,v in result.items() if k != 'full_words_through_3'},indent=2))
    else:
        sys.exit('Use freeze or run')
