"""Calibrate an unknown modular scale, then count the orthant join by binary carries."""

from functools import cache
from math import isqrt
import numpy as np


def calibrate(weights, p):
    atoms = {}
    for t in range(p.bit_length()):
        for u in (1, -1):
            atoms.setdefault(u*2**t % p, (t, u))
    trials = 0
    for candidate in sorted(atoms):
        trials += 1
        scale = candidate * pow(weights[0], -1, p) % p
        if all(scale*w % p in atoms for w in weights):
            return scale, [atoms[scale*w % p] for w in weights], trials
    raise ValueError("no single-bit calibration")


def physical_records(n, p, weights, cap):
    scale, atoms, trials = calibrate(weights, p)
    by_bit = {}
    for i,(j,u) in enumerate(atoms[1:], start=1):
        by_bit.setdefault(j, []).append((i,u))
    tasks = []
    for j in range(p.bit_length()):
        tasks.extend(by_bit.get(j, []))
        tasks.append(None)

    @cache
    def count(pos, carry, left, right, joint):
        if pos == len(tasks):
            return int(carry == 0)
        if tasks[pos] is None:
            return 0 if carry % 2 else count(pos+1,carry//2,left,right,joint)
        _,u = tasks[pos]
        total = 0
        for a in range(isqrt(min(left,joint))+1):
            for b in range(isqrt(min(right,joint-a*a))+1):
                total += count(pos+1,carry+u*(a-b),left-a*a,right-b*b,joint-a*a-b*b)
        return total

    table = []
    j0, u0 = atoms[0]
    max_weight = max(abs(u)*(1<<j) for j,u in atoms[1:])
    for c in range(-isqrt(cap),isqrt(cap)+1):
        if not c:
            continue
        joint = cap-c*c
        base = c*u0*(1<<j0)
        for k in range(-((joint*max_weight-base)//p), (joint*max_weight+base)//p+1):
            state = (0,base-k*p,cap//2,cap//2,joint)
            z = count(*state)
            if z:
                table.append((c,k,z,state))

    def unrank(index):
        for c,k,z,state in table:
            if index < z:
                break
            index -= z
        else:
            raise IndexError(index)
        x,y = [0]*n,[0]*n
        while True:
            pos,carry,left,right,joint = state
            if pos == len(tasks):
                assert index == carry == 0
                break
            if tasks[pos] is None:
                assert carry % 2 == 0
                state = (pos+1,carry//2,left,right,joint)
                continue
            i,u = tasks[pos]
            found = False
            for a in range(isqrt(min(left,joint))+1):
                for b in range(isqrt(min(right,joint-a*a))+1):
                    nxt = (pos+1,carry+u*(a-b),left-a*a,right-b*b,joint-a*a-b*b)
                    size = count(*nxt)
                    if index < size:
                        x[i],y[i],state,found = a,b,nxt,True
                        break
                    index -= size
                if found:
                    break
            assert found
        f = [a-b for a,b in zip(x,y)]
        f[0] = c
        assert sum(w*d for w,d in zip(weights,f)) % p == 0
        assert 0 < sum(t*t for t in f) <= cap
        return tuple(f)

    z = sum(rec[2] for rec in table)
    for index in sorted({0,z//2,z-1}):
        if z:
            unrank(index)
    states = count.cache_info().currsize
    count.cache_clear()
    return z, states, scale, trials


def audit(p, weights, cap):
    half = cap//2
    h = np.zeros((half+1,p),dtype=np.int64)
    h[0,0] = 1
    for w in weights[1:]:
        nxt = h.copy()
        for v in range(1,isqrt(half)+1):
            nxt[v*v:] += np.roll(h[:-v*v],v*w % p,axis=1)
        h = nxt
    nwords = int(h.sum())
    assert nwords**2 < 2**63
    z=0
    for c in range(-isqrt(cap),isqrt(cap)+1):
        if not c:
            continue
        shifted=np.roll(h,-c*weights[0] % p,axis=1)
        for e in range(half+1):
            for k in range(min(half,cap-c*c-e)+1):
                z+=int(h[e] @ shifted[k])
    return z,nwords


if __name__=="__main__":
    n,p,omega,tag=16,65537,2,37241
    weights=[tag*pow(omega,i,p) % p for i in range(n)]
    for cap in [4,5,24]:
        z,states,scale,trials=physical_records(n,p,weights,cap)
        check,nwords=audit(p,weights,cap)
        assert z==check
        print(f"n={n} p={p} cap={cap} catalog={nwords} records={z} "
              f"cached_states={states} scale={scale} calibration_trials={trials}")
