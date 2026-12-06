"""One input-seeded additive score on the native degree-16 ternary triple fixture.

Each quartet j,j+4,j+8,j+12 supplies two digits. Split into even and odd
lanes, aggregate (count, coordinate sums) mod 27 by native syndrome and score,
and compute every grade/score before decoding any word.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from random import Random

import numpy as np

from absolute_affine_tower import Place, norm, shell
from folded_anchor_windows import native_basis, reduce_rows
from native_affine_mask_readout import HALF, MOD, N, OMEGA, P, layer, rotated


BLOCK = N // 4
LOCAL = Place(4, 2)
LARGE = Place(N, 2)
MAX_WEIGHT = 2 * (2*BLOCK) * 9
MAX_SCORE = (2*BLOCK)*MAX_WEIGHT


def weights():
    rng = Random((N << 64) + (P << 32) + OMEGA)
    return np.array([[rng.randint(1, MAX_WEIGHT) for _ in range(9)]
                     for _ in range(2*BLOCK)], dtype=np.int64)


def half_table(phase, energy, salt, work):
    words, syndromes = layer(phase, energy)
    score = {m:np.zeros(len(words),dtype=np.int64) for m in (3,9)}
    for j in range(phase,BLOCK,2):
        # In the even/odd lane, the four physical positions are spaced by two.
        start = (j-phase)//2
        digits = words[:, start::BLOCK//2] @ np.asarray(LOCAL.basis)
        for r in range(2):
            for m in score:
                score[m] += salt[j+r*BLOCK, digits[:,r] % m]
        work["quartets read"] += len(words)
    out = {}
    for m, values in score.items():
        codes = syndromes*(MAX_SCORE+1) + values
        order = np.argsort(codes)
        keys, first, counts = np.unique(codes[order], return_index=True, return_counts=True)
        sums = np.add.reduceat(words[order],first,axis=0)
        buckets = defaultdict(list)
        for code,count,total in zip(keys,counts,sums,strict=True):
            residue, level = divmod(int(code),MAX_SCORE+1)
            buckets[residue].append((level,int(count)%MOD,total%MOD))
        out[m] = buckets
        work["aggregate half-table inserts"] += len(words)
        work["distinct half-table keys"] += len(keys)
    return out


def prices(cap, salt, work):
    tables = {(i,e):half_table(i,e,salt,work) for i in (0,1) for e in range(cap+1)}
    out = {}
    for e in range(1,cap+1):
        for m in (3,9):
            counts = np.zeros(MAX_SCORE+1,dtype=np.int64)
            sums = np.zeros((MAX_SCORE+1,N),dtype=np.int64)
            for el in range(e+1):
                left, right = tables[0,el][m], tables[1,e-el][m]
                for r, left_terms in left.items():
                    right_terms = right.get((-r)%P,())
                    work["syndrome lookup probes"] += 1
                    for s, a, u in left_terms:
                        for t, b, v in right_terms:
                            counts[s+t] += a*b
                            sums[s+t,::2] += b*u
                            sums[s+t,1::2] += a*v
                            work["joined aggregate score pairs"] += 1
            out[e,m] = counts%MOD, sums%MOD
            work["complete grade/score outputs"] += len(counts)
    return out


def full_score(x,salt,m):
    # Independent reconstruction from the absolute reading, with a check on
    # the quartet-to-larger-field digit ordering.
    reading = LARGE.label(x)
    for j in range(BLOCK):
        low, high = LOCAL.label(x[j::BLOCK])
        assert (low,high)==(reading[j],reading[j+BLOCK])
    return sum(int(salt[j,v%m]) for j,v in enumerate(reading))


def main():
    cap = min(norm(v) for v in reduce_rows(native_basis(N,P,OMEGA),.99))
    assert 4*cap<MOD*MOD
    salt = weights()
    work = Counter()
    bins = prices(cap,salt,work)
    recovered = {}
    for (e,m),(counts,total) in bins.items():
        got = {}
        for s in np.flatnonzero(counts==1):
            x = tuple(map(int,(total[s]+MOD//2)%MOD-MOD//2))
            if (norm(x)==e and sum(a*pow(OMEGA,j,P) for j,a in enumerate(x)) % P==0
                    and full_score(x,salt,m)==s):
                got[int(s)] = x
        recovered[e,m] = got

    physical_trials = 0
    shell_hits = {}
    for e in range(1,cap+1):
        words = shell(N,e)
        physical_trials += len(words)
        native = [x for x in words if sum(v*pow(OMEGA,j,P) for j,v in enumerate(x))%P==0]
        shell_hits[e] = native
        for m in (3,9):
            counts = np.zeros(MAX_SCORE+1,dtype=np.int64)
            tally = np.zeros((MAX_SCORE+1,N),dtype=np.int64)
            for x in native:
                s = full_score(x,salt,m)
                counts[s] += 1
                tally[s] += x
            assert np.array_equal(counts%MOD,bins[e,m][0])
            assert np.array_equal(tally%MOD,bins[e,m][1])
            assert all(x in native for x in recovered[e,m].values())
            if native:
                occupied = np.flatnonzero(counts)
                first = int(occupied[0])
                singleton = len(recovered[e,m])
                assert singleton == np.count_nonzero(counts==1)
                print(f"grade={e} modulus={m} nonempty window scores={len(occupied)},"
                      f" first score={first} multiplicity={counts[first]},"
                      f" occupancy={dict(sorted(Counter(map(int,counts[occupied])).items()))}")
                print(f"  all-score verified mass={Fraction(singleton,MAX_SCORE+1)},"
                      f" occupied-score verified mass={Fraction(singleton,len(occupied))},"
                      f" signed closure={len(rotated(recovered[e,m].values()))}/{len(native)}")
    assert recovered[cap,9] and not recovered[cap,3]
    print(f"native n={N},p={P},omega={OMEGA}, cap={cap}, scores=0..{MAX_SCORE},"
          f" grade counts={[len(x) for x in shell_hits.values()]},"
          f" uniform grade and score mass={Fraction(len(recovered[cap,9]),cap*(MAX_SCORE+1))}")
    print("production and controls",dict(sorted(work.items())))
    print(f"independent audit examined {physical_trials} words and checked every score vector")


if __name__ == "__main__":
    main()
