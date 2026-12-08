"""Exact audit-only carry-orbit variant; does not alter the reference implementation.

Uses signed negacyclic rotation symmetry before lift pricing. This reduces redundant
work in the existing promised scalar regime; it is not a general QP SVP solver.
"""
import importlib.util
import json
from collections import Counter
from itertools import combinations, product
from math import isqrt
from pathlib import Path
from time import perf_counter

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location("half_prefix_reference", ROOT / "research-audits/dyadic-single-row/check_half_prefix.py")
ref = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(ref)


def sparse_rotated(word, pivot, n):
    sign = 1 if dict(word)[pivot] > 0 else -1
    return tuple(sorted(((i-pivot) % n, sign*a*(1 if i >= pivot else -1))
                        for i,a in word))


def positive_magnitudes(length, budget):
    if length == 0:
        yield ()
        return
    for a in range(1, isqrt(budget-length+1)+1):
        for rest in positive_magnitudes(length-1,budget-a*a):
            yield (a,)+rest


def orbit_ball(n, bound, counts):
    yield (0,)*n
    for support in range(1,min(n,bound)+1):
        for tail in combinations(range(1,n),support-1):
            places=(0,)+tail
            for magnitudes in positive_magnitudes(support,bound):
                for signs in product((-1,1),repeat=support-1):
                    word=tuple(zip(places,(magnitudes[0],)+tuple(a*s for a,s in zip(magnitudes[1:],signs))))
                    counts['anchored candidates']+=1
                    if any(sparse_rotated(word,p,n)<word for p in tail):
                        counts['canonical rejects']+=1
                        continue
                    counts['nonzero carry orbits']+=1
                    values=dict(word)
                    yield tuple(values.get(i,0) for i in range(n))


def rotate(a,shift):
    n=len(a)
    out=[0]*n
    for j,v in enumerate(a):
        q,jj=divmod(j+shift,n)
        out[jj]=v*(-1 if q & 1 else 1)
    return tuple(out)


def orbit_carry_shell(K,S,M):
    counts=Counter()
    original=ref.integer_ball
    ref.integer_ball=lambda n,bound: orbit_ball(n,bound,counts)
    start=perf_counter()
    try:
        best,partial,inner=ref.carry_shell(K,S,M)
    finally:
        ref.integer_ball=original
    complete={(rotate(x,j),rotate(y,j)) for x,y in partial for j in range(2*len(K))}
    counts.update(inner)
    counts['elapsed seconds']=perf_counter()-start
    return best,complete,counts


def main():
    # Same predeclared panel as the reference; all comparisons are complete sets.
    panel=[(K,S,M) for S in (1,2,4,8) for M in (1,2,4)
           for K in product(range(M),repeat=2)]
    panel += [(K,2,4) for K in [(0,0,0,0),(1,0,0,0),(0,1,0,0),(1,1,1,0),(2,2,0,0)]]
    panel += [((1,1,0,1),4,4)]
    total=Counter()
    old=Counter()
    for K,S,M in panel:
        H=tuple((int(i==0)+S*a)%(S*M) for i,a in enumerate(K))
        best,shell,counts=orbit_carry_shell(K,S,M)
        direct=ref.direct_shell(H,S*M)
        baseline=ref.carry_shell(K,S,M)
        assert (best,shell)==direct==(baseline[0],baseline[1]),(K,S,M)
        total.update(counts)
        old.update(baseline[2])
    # Independently verify the representative partition, including non-unit magnitudes.
    orbit_tests=0
    for n in [2,4,8]:
        for cap in range(1,7):
            reps=set(orbit_ball(n,cap,Counter()))
            expanded={rotate(a,j) for a in reps for j in range(2*n)}
            full=set(ref.integer_ball(n,cap))
            assert expanded==full
            assert len(full)==1+(len(reps)-1)*2*n
            orbit_tests+=1
    result={'graphs':len(panel),'complete_shell_comparisons':'PASS','orbit_partition_tests':orbit_tests,
            'reference_counts':dict(old),'orbit_variant_counts':dict(total),
            'scope':'Classical exact scalar half-prefix variant; no unrestricted QP claim.'}
    print(json.dumps(result,indent=2))

if __name__=='__main__':
    main()
