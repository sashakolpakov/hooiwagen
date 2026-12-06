"""Random linear masks and first physical moments on the native triple fixture.

The fixed menu is generated from (n,p,omega) before querying the shell. Each
query reads only (count, sum of 16 physical coordinates) modulo 27, after a
syndrome join of actual half-word tables. It never forms a word pair.
"""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from math import ceil, log
from random import Random

import numpy as np

from absolute_affine_tower import Place, norm, shell
from folded_anchor_windows import native_basis, reduce_rows
from orbit_power_moments import N, OMEGA, P


HALF = N // 2
MOD = 27
TRIALS = 32
LOCAL = Place(N, 2)
WIDTHS = range(ceil(log(2*N, 3)) + 1)


@dataclass(frozen=True)
class Mask:
    rows: tuple
    rhs: tuple
    high: tuple
    target: int


def menu():
    seed = (N << 64) + (P << 32) + OMEGA
    rng = Random(seed)
    masks = []
    for b in WIDTHS:
        for _ in range(TRIALS):
            rows = tuple(tuple(rng.randrange(3) for _ in range(HALF)) for _ in range(b))
            rhs = tuple(rng.randrange(3) for _ in rows)
            high = tuple(rng.randrange(9) for _ in range(HALF))
            masks.append(Mask(rows, rhs, high, rng.randrange(9)))
    return masks


@cache
def layer(phase, e):
    records = np.array(shell(HALF, e), dtype=np.int64)
    native_weights = [pow(OMEGA, phase + 2*i, P) for i in range(HALF)]
    return records, records @ native_weights % P


def linear_rows(mask, phase):
    # Project the input powers before reading the half-word coordinates.
    basis = np.array(LOCAL.basis[phase::2], dtype=np.int64)
    return basis @ np.array(mask.rows + (mask.high,), dtype=np.int64).T


def grouped(records, labels):
    order = np.argsort(labels)
    unique, first, counts = np.unique(labels[order], return_index=True, return_counts=True)
    sums = np.add.reduceat(records[order], first, axis=0)
    return unique, counts % MOD, sums % MOD


def half_tables(mask, phase, cap, work):
    weights = linear_rows(mask, phase)
    tables = {}
    for e in range(cap + 1):
        records, prime = layer(phase, e)
        readings = records @ weights
        key = prime if phase==0 else -prime % P
        for j, target in enumerate(mask.rhs):
            value = readings[:,j] if phase==0 else target - readings[:,j]
            key = 3*key + value % 3
        value = readings[:,-1] if phase==0 else mask.target - readings[:,-1]
        for extra_mod in (3,9):
            code = extra_mod*key + value % extra_mod
            table = grouped(records, code)
            tables[e,extra_mod] = table
            work["aggregate half-table inserts"] += len(records)
            work["stored distinct half keys"] += len(table[0])
        work["half-words projected"] += len(records)
    return tables


def read(e, extra, left, right, work):
    n = 0
    sums = np.zeros(N,dtype=np.int64)
    for cost in range(e+1):
        lkeys, lc, ls = left[cost,extra]
        rkeys, rc, rs = right[e-cost,extra]
        common, i, j = np.intersect1d(lkeys, rkeys, assume_unique=True, return_indices=True)
        n += int(lc[i] @ rc[j])
        sums[::2] += rc[j] @ ls[i]
        sums[1::2] += lc[i] @ rs[j]
        work["sorted half-bucket joins"] += 1
        work["matching aggregate keys"] += len(common)
    return (n % MOD,) + tuple(map(int, sums % MOD))


def accepts(x, mask, extra):
    reading = LOCAL.label(x)
    for row, v in zip(mask.rows, mask.rhs, strict=True):
        if sum(a*b for a,b in zip(reading,row)) % 3 != v:
            return False
    return sum(a*b for a,b in zip(reading,mask.high)) % extra == mask.target % extra


def extract(observed, e, mask, extra):
    if observed[0] != 1:
        return None
    x = tuple((u+MOD//2) % MOD - MOD//2 for u in observed[1:])
    original = sum(a*pow(OMEGA,i,P) for i,a in enumerate(x)) % P
    return x if norm(x)==e and original==0 and accepts(x,mask,extra) else None


def rotated(words):
    out = set()
    for x in words:
        for _ in range(2*N):
            out.add(x)
            x = (-x[-1],) + x[:-1]
    return out


def main():
    cap = min(norm(v) for v in reduce_rows(native_basis(N,P,OMEGA),.99))
    assert MOD**2 > 4*cap
    masks = menu()
    work, history = Counter(), {}
    for index, mask in enumerate(masks):
        left, right = (half_tables(mask, phase, cap, work) for phase in (0,1))
        for e in range(1,cap+1):
            for extra in (3,9):
                history[index,e,extra] = read(e,extra,left,right,work)
    extracted = {(i,e,m):extract(obs,e,masks[i],m) for (i,e,m),obs in history.items()}
    # Direct physical enumeration is used only after every query and extraction.
    native_shells, original_count = {}, 0
    for e in range(1,cap+1):
        data = shell(N,e)
        original_count += len(data)
        native_shells[e] = [x for x in data if sum(a*pow(OMEGA,j,P)
                            for j,a in enumerate(x)) % P == 0]
    grade = min(e for e,x in native_shells.items() if x)
    actual = {}
    for (i,e,extra), obs in history.items():
        true = [x for x in native_shells[e] if accepts(x,masks[i],extra)]
        expected = (len(true) % MOD,) + tuple(sum(x[j] for x in true) % MOD for j in range(N))
        assert obs == expected
        if extracted[i,e,extra] is not None:
            assert extracted[i,e,extra] in true
        actual[i,e,extra] = len(true)
    for extra in (3,9):
        for b in WIDTHS:
            indices = [i for i,m in enumerate(masks) if len(m.rows)==b]
            occupancy = Counter(actual[i,grade,extra] for i in indices)
            hits = sum(extracted[i,grade,extra] is not None for i in indices)
            print(f"extra modulus {extra}, {b} trit rows, occupancy {dict(sorted(occupancy.items()))},"
                  f" verified singleton mass {hits}/{len(indices)}")
    hits = [x for (i,e,m),x in extracted.items() if e==grade and m==9 and x is not None]
    assert hits and all(extracted[i,grade,3] is None for i in range(len(masks)))
    orbit = rotated(hits)
    assert orbit <= set(native_shells[grade])
    full_hits = sum(x is not None for (i,e,m),x in extracted.items() if m==9)
    print(f"degree={N} cap={cap} shell sizes={[len(v) for v in native_shells.values()]},"
          f" fixed {len(masks)}-mask all-width mass at grade={Fraction(len(hits),len(masks))};"
          f" uniform grade and mask mass={Fraction(full_hits,cap*len(masks))}")
    print(f"distinct decoded words={len(set(hits))}; signed closure={len(orbit)}/{len(native_shells[grade])};"
          f" example={min(hits)}")
    print("charged production (includes the lower-precision controls)", dict(sorted(work.items())))
    print(f"independent verification: {original_count} physical words,"
          f" {len(history)} modular output vectors checked")


if __name__ == "__main__":
    main()
