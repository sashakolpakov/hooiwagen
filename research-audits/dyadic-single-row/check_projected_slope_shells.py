"""Exact projection and Cauchy bounds for all H=1 mod 2, n=4, Q=4,8."""

from collections import Counter, defaultdict
from itertools import product
from math import isqrt


N, CAP = 4, 8
SCALE = 1 << 48  # Upper-enclose each square root by a dyadic rational.


def ceil_sqrt(k):
    r = isqrt(k)
    return r + (r * r < k)


def ring_product(a, b, q):
    return tuple(
        (sum(a[j] * b[i-j] for j in range(i+1))
         - sum(a[j] * b[N+i-j] for j in range(i+1, N))) % q
        for i in range(N)
    )


def independent_counts(slopes, q, small):
    # Direct physical x,y enumeration. Test membership by the congruence
    # at each affordable y, independently of orbit averages and shell norms.
    by_residue = defaultdict(list)
    for y, j in small:
        by_residue[tuple(yi % q for yi in y)].append(j)
    tables = {}
    for h in slopes:
        counts = [0] * (CAP + 1)
        for x, i in small:
            for j in by_residue[ring_product(h, x, q)]:
                if i+j <= CAP:
                    counts[i+j] += 1
        tables[h] = counts
    return tables


def run(q):
    depth = N * (q.bit_length()-1)
    one, pi = (1, 0, 0, 0), (1, 1, 0, 0)
    ring = list(product(range(q), repeat=N))
    index = {a: i for i, a in enumerate(ring)}
    slopes = [a for a in ring if tuple(x % 2 for x in a) == one]
    small = [(x, sum(v*v for v in x))
             for x in product(range(-isqrt(CAP), isqrt(CAP)+1), repeat=N)
             if sum(v*v for v in x) <= CAP]
    actual = independent_counts(slopes, q, small)
    native = [Counter() for _ in range(CAP+1)]
    for x, i in small:
        native[i][index[tuple(v % q for v in x)]] += 1
    raw_norm = [sum(count**2 for count in shell.values()) for shell in native]

    powers = [one]
    for _ in range(depth):
        powers.append(ring_product(powers[-1], pi, q))
    assert powers[-1] == (0,) * N and any(powers[-2])
    orbit = list(range(len(ring)))
    endpoint_peer = tuple((a+b) % q for a, b in zip(one, powers[-2]))
    endpoints = {}
    summaries = []
    for ell in range(depth, 0, -1):
        if ell < depth:
            # K_ell/K_{ell+1} has two elements. Its nontrivial coset
            # interchanges previous orbits unless it fixes that orbit.
            step = tuple((a+b) % q for a, b in zip(one, powers[ell]))
            partner = [index[ring_product(step, x, q)] for x in ring]
            assert len(set(partner)) == len(ring)
            orbit = [min(orbit[i], orbit[j]) for i, j in enumerate(partner)]
        sizes = Counter(orbit)
        common = 1 << (depth-ell)
        assert all(common % u == 0 for u in sizes.values())
        masses = {}
        for grade, shell in enumerate(native):
            for i, count in shell.items():
                key = orbit[i]
                masses.setdefault(key, Counter())[grade] += count
        residual = [common * value for value in raw_norm]
        for key, row in masses.items():
            for grade, val in row.items():
                residual[grade] -= val**2 * (common // sizes[key])
        assert min(residual) >= 0
        errors = [sum(ceil_sqrt(residual[i]*residual[b-i]*SCALE**2)
                      for i in range(b+1)) for b in range(CAP+1)]

        if ell >= N:
            # Entire slope cosets here lie in our independently checked pool.
            by_prefix = defaultdict(lambda: [0] * (CAP+1))
            for h, counts in actual.items():
                prefix = by_prefix[orbit[index[h]]]
                for b, value in enumerate(counts):
                    prefix[b] += value
        per_prefix = {}
        exact, decided, certified_min, parity_min, within_cap = 0, 0, 0, 0, 0
        for h, counts in actual.items():
            key = orbit[index[h]]
            if key not in per_prefix:
                center = [0] * (CAP+1)
                for k, row in masses.items():
                    hk = orbit[index[ring_product(h, ring[k], q)]]
                    other = masses.get(hk)
                    if other:
                        fac = common // sizes[k]
                        for i, vi in row.items():
                            for j, vj in other.items():
                                if i+j <= CAP:
                                    center[i+j] += fac*vi*vj
                if ell >= N:
                    assert sizes[key] == common
                    assert center == by_prefix[key]
                per_prefix[key] = center
            center = per_prefix[key]
            assert center[0] == common and errors[0] == 0 and counts[0] == 1
            no_smaller = no_smaller_even = True
            for b in range(1, CAP+1):
                assert counts[b] % (2*N) == 0
                assert abs(counts[b]*common-center[b])*SCALE <= errors[b]
                denom = 2*N*common*SCALE
                lo = max(0, -((errors[b]-center[b]*SCALE)//denom))
                hi = (center[b]*SCALE+errors[b])//denom
                exact += (hi == lo)
                decided += (hi == 0 or lo > 0)
                if no_smaller and lo > 0:
                    certified_min += 1
                    assert counts[b] > 0 and not any(counts[1:b])
                no_smaller = no_smaller and hi == 0
                # H=1 mod 2 gives identical track parities, hence even grade.
                if b % 2:
                    assert counts[b] == 0
                else:
                    if no_smaller_even and lo > 0:
                        parity_min += 1
                        assert counts[b] > 0 and not any(counts[1:b])
                    no_smaller_even = no_smaller_even and hi == 0
                if ell >= depth-1 and b == 2 and h in (one, endpoint_peer):
                    endpoints[ell, h] = (2*N*lo, 2*N*hi, counts[b])
            within_cap += any(counts[1:])
        assert all(counts[0] == 1 for counts in actual.values())
        summaries.append((ell, exact, decided, certified_min, parity_min, within_cap))

    assert endpoints[depth-1, one] == (0, 2*N, 2*N)
    assert endpoints[depth-1, endpoint_peer] == (0, 2*N, 0)
    assert endpoints[depth, one] == (2*N, 2*N, 2*N)
    assert endpoints[depth, endpoint_peer] == (0, 0, 0)
    assert {counts[2] for counts in actual.values()} == {0, 2*N}
    cases = len(slopes) * CAP * depth
    print(f"Q={q}  slopes={len(slopes)}  positive-grade bound checks={cases}")
    print("ell  exact-count  zero/positive  certified-min  with-evenness  within-cap")
    for ell, exact, decided, first, parity_first, total in reversed(summaries):
        print(f"{ell:3} {exact:12} {decided:14} {first:14} {parity_first:14} {total:11}")
    print(f"B=2 shared penultimate prefix {one}, {endpoint_peer}: "
          f"interval [0,{2*N}], exact endpoints {2*N},0")
    return cases


if __name__ == "__main__":
    print("Total positive-grade checks:", sum(run(q) for q in (4, 8)))
