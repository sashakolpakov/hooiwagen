"""Deterministic numerical support intersection after at most one extra physical pin."""

from math import isqrt
import numpy as np
import orthant_residue_cores as ort


def intersection_witness(left, right):
    if left is None or right is None:
        return None
    basis = [(np.ones((1, 1), dtype=np.int64), 0)]
    for j in reversed(range(len(left))):
        keep = []
        pivots = {}
        for tail, suffix in basis:
            for bit in (0, 1):
                value = (left[j][bit] @ tail @ right[j][bit].T) % 2
                packed = np.packbits(value, axis=None, bitorder="little").tobytes()
                residual = int.from_bytes(packed, "little")
                while residual:
                    leading = residual.bit_length()-1
                    if leading not in pivots:
                        pivots[leading] = residual
                        keep.append((value, suffix | (bit << j)))
                        break
                    residual ^= pivots[leading]
        if not keep:
            return None
        basis = keep
    return basis[0][1]


def at(core, residue):
    if core is None:
        return 0
    row=np.ones((1,1),dtype=np.int64)
    for j,pair in enumerate(core):
        row=(row @ pair[(residue >> j) & 1]) % 2
    return int(row[0,0])


def inverse(prefix, weights, energy, residue, p):
    out=[]
    for j in range(len(weights),0,-1):
        options=[a for a in range(isqrt(energy)+1)
                 if at(prefix[j-1][energy-a*a],(residue-a*weights[j-1])%p)]
        assert len(options)==1
        a=options[0]
        out.append(a)
        energy-=a*a
        residue=(residue-a*weights[j-1])%p
    assert energy==residue==0
    return list(reversed(out))


def search(n,p,w,upper):
    ort.FIELD=2
    all_weights=[pow(w,j,p) for j in range(n)]
    trials=0
    compiled=0
    max_rank=0
    for cap in range(1,upper+1):
        half=(cap-1)//2
        for pinned in [None]+(list(range(1,n)) if cap%2==0 else []):
            sites=[j for j in range(1,n) if j!=pinned]
            weights=[all_weights[j] for j in sites]
            prefix,_,peak=ort.compile_inputs(weights,p,half)
            compiled+=1
            max_rank=max(max_rank,peak)
            fixed_values=[0] if pinned is None else [v for v in range(-isqrt(cap),isqrt(cap)+1) if v]
            for c in range(1,isqrt(cap)+1):  # antipodes permit a positive pivot
                for d in fixed_values:
                    delta=(c+(d*all_weights[pinned] if pinned is not None else 0))%p
                    joint=cap-c*c-d*d
                    for e in range(min(half,joint)+1):
                        for h in range(min(half,joint-e)+1):
                            left=prefix[-1][e]
                            right=ort.shifted(prefix[-1][h],delta,p)
                            trials += 1
                            r = intersection_witness(left, right)
                            if r is not None:
                                x=inverse(prefix,weights,e,r,p)
                                y=inverse(prefix,weights,h,(r+delta)%p,p)
                                f=[0]*n
                                f[0]=c
                                if pinned is not None:
                                    f[pinned]=d
                                for i,a,b in zip(sites,x,y):
                                    f[i]=a-b
                                assert sum(a*t for a,t in zip(f,all_weights))%p==0
                                assert sum(a*a for a in f)<=cap
                                print(f"n={n} p={p} first_cap={cap} second_site={pinned} "
                                      f"max_binary_rank={max_rank} compiled={compiled} "
                                      f"support_checks={trials} selected_key={r} word={f}")
                                return f
    raise AssertionError("finite trial failed")


if __name__=="__main__":
    from orthant_neighbor_state import bounded_words
    for n,p,w,upper in [(8,337,191,6),(16,1153,194,4)]:
        f=search(n,p,w,upper)
        q=sum(a*a for a in f)
        lower=min(e for _,e,t in bounded_words([pow(w,i,p) for i in range(n)],q,True)
                  if e and t%p==0)
        assert lower==q
