"""Price an isolated quartet score using only a five-residue carry register.

The counters are energy, bounded additive score and S mod M. Exact raw-S
powers live in the moment payload only. The production solver does not index
by the native prime, retain a list of S values, or receive candidate words.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from math import comb, gcd, isqrt

import numpy as np
from flint import fmpz_mat

from absolute_affine_tower import norm, shell
from folded_anchor_windows import native_basis, reduce_rows
from native_joint_trit_grams import passes
from native_quartet_score import BLOCK, LOCAL, MAX_SCORE, N, OMEGA, P, full_score, weights


DEGREE_CAP = 8


@cache
def shift_matrix(shift, order):
    return np.array([[comb(i,j)*shift**(i-j) if j<=i else 0 for j in range(order+1)]
                     for i in range(order+1)], dtype=object)


def local_moves(j, cap, salt, prime_row):
    out = defaultdict(list)
    for e in range(cap+1):
        for x in shell(4,e):
            a,b = LOCAL.label(x)
            score = int(salt[j,a] + salt[BLOCK+j,b])
            shift = sum(prime_row[j+k*BLOCK]*v for k,v in enumerate(x))
            out[e].append((x,score,shift))
    return out


def transfer(cap, salt, prime_row, modulus, order, marked, work):
    cols = N+1 if marked else 1
    one = np.zeros((order+1,cols),dtype=object)
    one[0,0] = 1
    states = {(0,0,0):one}
    for j in range(BLOCK):
        moves = local_moves(j,cap,salt,prime_row)
        new = {}
        for (e,s,r), value in states.items():
            for extra in range(cap-e+1):
                for digits,weight,shift in moves[extra]:
                    key = (e+extra,s+weight,(r+shift)%modulus)
                    update = shift_matrix(shift,order) @ value
                    if marked:
                        for k,x in enumerate(digits):
                            if x:
                                update[:,1+j+k*BLOCK] += x * update[:,0]
                    if key in new:
                        new[key] += update
                    else:
                        new[key] = update
                    work["quartet DP transitions"] += 1
        states = new
        work["summed layer sizes"] += len(states)
        work["peak layer size"] = max(work["peak layer size"],len(states))
    work["terminal energy/score/small-residue states"] = len(states)
    power_sums = {}
    total = sum(v*v for v in prime_row)
    inv = pow(P,-1,modulus)
    for (e,s,r), value in states.items():
        t = (r*inv + modulus//2) % modulus - modulus//2
        if e==0 or abs(t)>isqrt(e*total)//P:
            continue
        shifted = shift_matrix(-P*t,order) @ value
        for i in range(1,order+1):
            factor = modulus**i
            assert not any(shifted[i,:] % factor)
            shifted[i,:] //= factor
        if (e,s) in power_sums:
            power_sums[e,s] += shifted
        else:
            power_sums[e,s] = shifted
        work["merged admissible carry states"] += 1
    return power_sums


def get_guard(moments, k, work):
    # Gram of D,D^2,...,D^(k+1). Its rank equals the smaller of k+1
    # and the number of distinct nonzero discrepancies on this bin.
    gram = fmpz_mat([[int(moments[i+j+2]) for j in range(k+1)] for i in range(k+1)])
    work["ordinary guard ranks"] += 1
    h = gram.rank()
    if h > k:
        return None
    small = fmpz_mat([[gram[i,j] for j in range(h+1)] for i in range(h+1)])
    kernel, nullity = small.nullspace()
    assert nullity==1 and kernel[0,0]
    # A(D)/A(0) equals the zero-discrepancy indicator on this entire bin.
    a = tuple(int(kernel[i,0]) for i in range(h+1))
    assert sum(a[i]*a[j]*int(moments[i+j+2]) for i in range(h+1) for j in range(h+1))==0
    work["exact null polynomials"] += 1
    return a


def evaluate_guard(a, column):
    value = sum(c*int(m) for c,m in zip(a,column))
    q,r = divmod(value,a[0])
    assert r==0
    return q


def main():
    cap = min(norm(x) for x in reduce_rows(native_basis(N,P,OMEGA),.99))
    prime_row = [(pow(OMEGA,i,P)+P//2)%P-P//2 for i in range(N)]
    radius = isqrt(cap*sum(a*a for a in prime_row))//P
    modulus = 2*radius+1
    assert gcd(P,modulus)==1
    salt = weights()
    unmarked_work, cheap_work, algebra = Counter(),Counter(),Counter()
    # Actual witness pass. Count one and zero squared discrepancy imply a
    # genuine singleton, so its zeroth marked moments are the physical word.
    cheap = transfer(cap,salt,prime_row,modulus,2,True,cheap_work)
    hits = {}
    for (e,s), table in cheap.items():
        if table[0,0]==1 and table[2,0]==0:
            x = tuple(map(int,table[0,1:]))
            assert norm(x)==e and full_score(x,salt,9)==s
            assert sum(c*v for c,v in zip(prime_row,x))%P==0
            hits[e,s] = x
    assert hits
    # Independent high-order control for minimum degrees of exact null guards.
    moments = transfer(cap,salt,prime_row,modulus,2*DEGREE_CAP+2,False,unmarked_work)
    # Price all score windows first. Absent bins have exactly zero true words.
    guards, singletons, totals = {},{},{}
    for key, matrix in moments.items():
        a = get_guard(matrix[:,0],DEGREE_CAP,algebra)
        if a is None:
            continue
        count = evaluate_guard(a,matrix[:,0])
        assert count >= 0
        guards[key] = a
        totals[key] = count
        if count==1:
            singletons[key] = a
    assert singletons
    cheapest = min(len(a)-1 for a in singletons.values())
    chosen = {key:a for key,a in singletons.items() if len(a)-1==cheapest}
    assert cheapest==0 and set(chosen)==set(hits)
    unscored = {}
    for e in range(1,cap+1):
        rows = [a[:,0] for (g,_),a in moments.items() if g==e]
        if rows:
            unscored[e] = get_guard(sum(rows),DEGREE_CAP,algebra)

    # An optional stronger use of the moments certifies the cheaper grades.
    # A real native record contributes e0 e0^T to every power Gram at D=0.
    # Intersect all remaining *score IDs*, keeping no physical syndrome.
    incumbent = min(e for e,s in hits)
    live = {key for key in moments if key[0]<incumbent}
    extra_work = {}
    for j in range(3):
        m = 1 + (modulus-1)*2**j
        if j==0:
            data = moments
        else:
            extra_work[m] = Counter()
            data = transfer(incumbent-1,salt,prime_row,m,2*DEGREE_CAP+2,False,extra_work[m])
        live &= data.keys()
        algebra["necessary one-atom PSD tests"] += len(live)
        live = {key for key in live if passes(data[key][:,0],0,DEGREE_CAP+1,1)}
        print(f"lower-grade one-atom test M={m}, surviving scores={len(live)}")
        if not live:
            break
    assert not live
    # Independent audit of every count certificate and every reported word.
    native = defaultdict(list)
    seen = 0
    for e in range(1,cap+1):
        for x in shell(N,e):
            seen += 1
            if not sum(c*v for c,v in zip(prime_row,x))%P:
                native[e,full_score(x,salt,9)].append(x)
    for key, count in totals.items():
        assert len(native.get(key,()))==count
    for key,x in hits.items():
        assert native[key]==[x]
    assert all(key in moments for key in native)
    for e in range(1,cap+1):
        present = sum(g==e for g,_ in moments)
        certified = sum(g==e for g,_ in guards)
        n_single = Counter(len(a)-1 for (g,_),a in singletons.items() if g==e)
        pooled = unscored.get(e)
        comparison = f">{DEGREE_CAP}" if pooled is None else str(len(pooled)-1)
        print(f"grade={e} populated/certified={present}/{certified},"
              f" singleton bins by exact minimum degree={dict(sorted(n_single.items()))},"
              f" unscored minimum zero-guard degree={comparison}")
    print(f"n={N},p={P},omega={OMEGA}, R={radius}, M={modulus},"
          f" witness raw/marked order=2, control max raw order={2*DEGREE_CAP+2}")
    print("recovered (grade,score) and words",sorted(hits.items()))
    print("uniform-all-grade/score verified mass",Fraction(len(hits),cap*(MAX_SCORE+1)))
    print("one-pass low-order witness DP",dict(sorted(cheap_work.items())))
    print("high-order DP",dict(sorted(unmarked_work.items())))
    for m, work in extra_work.items():
        print(f"extra lower-grade DP at M={m}", dict(sorted(work.items())))
    print("rational certificates",dict(sorted(algebra.items())),"independent physical audit",seen)


if __name__ == "__main__":
    main()
