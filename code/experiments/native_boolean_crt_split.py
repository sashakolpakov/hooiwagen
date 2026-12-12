"""Exact finite replay of the small-prime sign-split tables on a supplied support."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import comb, prod
from random import Random

P = 79228162514264337593544297601
OMEGA = 10036722331269305444635444603
MAGNITUDES = (
    3,
    0,
    0,
    0,
    4,
    1,
    0,
    6,
    3,
    0,
    1,
    0,
    4,
    1,
    2,
    3,
    5,
    0,
    3,
    5,
    0,
    2,
    1,
    2,
    0,
    1,
    1,
    3,
    2,
    1,
    0,
    2,
)


def split(counts):
    first = tuple(c // 2 for c in counts)
    return first, tuple(c - a for c, a in zip(counts, first))


def representations(counts):
    return prod(comb(c, c // 2) for c in counts)


def factor_count(count):
    r = 0
    while count >= 6:
        count //= 6
        r += 1
    return r


def arm(weights, lanes, counts, target, rng, stats):
    first, second = split(counts)
    r1 = factor_count(representations(counts))
    r2 = factor_count(min(representations(first), representations(second)))
    primes = [rng.choice((3, 5)) for _ in range(r1)]
    m1, m2 = prod(primes), prod(primes[:r2])
    r, u, v = map(rng.randrange, (m1, m2, m2))
    stats["arms"] += 1

    @cache
    def physical(lane, size):
        records = []
        for sites in combinations(lanes[lane], size):
            records.append((sum(weights[i] for i in sites), sum(1 << i for i in sites)))
        stats["physical_records"] += len(records)
        return records

    def join(left, right, modulus, key):
        buckets = defaultdict(list)
        for value, mask in right:
            buckets[value % modulus].append((value, mask))
        for value, mask in left:
            for other, other_mask in buckets.get((key - value) % modulus, ()):
                stats["modular_pairs"] += 1
                if not mask & other_mask:
                    yield value + other, mask | other_mask

    def quarter(sizes, key):
        return list(join(physical(0, sizes[0]), physical(1, sizes[1]), m2, key))

    def half(sizes, key, quarter_key):
        a, b = split(sizes)
        left = quarter(a, quarter_key)
        right = quarter(b, key - quarter_key)
        return set(join(left, right, m1, key))

    left, right = half(first, r, u), half(second, target - r, v)
    # Dict sizes are checked using the physical first-shell promise.
    lookup = {value: mask for value, mask in right}
    assert len(lookup) == len(right)
    for value, mask in left:
        other = lookup.get(target - value)
        if other is not None and not mask & other:
            yield mask | other, (m1, m2)


def controls(weights):
    halves = []
    for indices in (range(len(weights) // 2), range(len(weights) // 2, len(weights))):
        table = [(0, 0)]
        for i in indices:
            table += [(x + weights[i], mask | (1 << i)) for x, mask in table]
        halves.append(table)
    wanted = (sum(weights) * pow(2, -1, P)) % P
    table = {value % P: mask for value, mask in halves[1]}
    assert len(table) == len(halves[1])
    return {
        mask | table[(wanted - value) % P]
        for value, mask in halves[0]
        if (wanted - value) % P in table
    }


def main():
    # Rotate the published magnitude vector by 22 for a balanced finite test.
    d = MAGNITUDES[-22:] + MAGNITUDES[:-22]
    sites = [i for i, value in enumerate(d) if value]
    weights = [((d[i] * pow(OMEGA, i, P) + P // 2) % P) - P // 2 for i in sites]
    s = len(weights)
    bound = sum(map(abs, weights))
    congruence = sum(weights) * pow(2, -1, P) % P
    targets = range(-bound + ((congruence + bound) % P), bound + 1, P)
    assert sum(t * t for t in d) == 190 and pow(OMEGA, len(d), P) == P - 1

    rng, stats, found = Random(20261204), Counter(), set()
    for k in range(s // 2 + 1):
        counts = (k // 2, k - k // 2)
        for start in range(s):
            order = tuple((start + i) % s for i in range(s))
            lanes = (order[: s // 2], order[s // 2 :])
            for target in targets:
                for mask, moduli in arm(weights, lanes, counts, target, rng, stats):
                    assert mask.bit_count() == k
                    signed = [1 if mask >> i & 1 else -1 for i in range(s)]
                    assert sum(z * w for z, w in zip(signed, weights)) % P == 0
                    found.add(mask)
                    stats["hits"] += 1
                    assert moduli[0] > moduli[1] > 1
    # This separate complete control uses no planted sign or target.
    expected = controls(weights)
    assert len(expected) == 2 and found == expected
    print(
        f"n={len(d)} support={s} energy={sum(t * t for t in d)} targets={len(targets)}"
    )
    print(f"distinct_orientations={len(found)} complete_control_half_sizes=2048,2048")
    print(" ".join(f"{key}={stats[key]}" for key in sorted(stats)))


if __name__ == "__main__":
    main()
