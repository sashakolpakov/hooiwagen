"""Exact cost certificate and raw-rank, overlap, and endpoint-deduplication replay."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from random import Random

from finite_harmonic_join import entropy_lower, log2_bounds


def verify_exponents():
    cap = Q(".067600")
    def rates(B, odd, pad, radix, extra_bits):
        t = Q(1, radix)
        theta = 1 + 2*t + 2*t**4/(1-t**5)
        volume = log2_bounds(theta)[1] + ((B+odd)/8+pad)*log2_bounds(1/t)[1]
        memory = max(volume/2, volume-odd/2-extra_bits)
        return max(memory, 3*volume/2-odd-extra_bits), memory

    unpadded = rates(cap, cap, 0, 116, 0)
    assert unpadded[0] < Q(".14325") and unpadded[1] < Q(".10677")
    pad, zeros = Q(".0017"), Q(".9661")
    bits = pad+zeros*entropy_lower(pad/zeros)
    assert bits > Q(".01970626")
    upper = pad-pad*log2_bounds(pad)[0]-(1-pad)*log2_bounds(1-pad)[0]
    assert upper < Q(".020") < Q(".064")*Q(".85")/2
    assert cap/2+4*pad < Q(".064")
    assert cap/4+pad < Q(".064")/3
    bounds = [rates(cap, cap, pad, 106, bits),
              rates(Q(".064"), Q(".064"), 0, 116, 0),
              rates(cap, Q(".85")*cap, 0, 116, 0)]
    gates, memory = map(max, zip(*bounds))
    assert gates < Q(".14086") and memory < Q(".10314")
    print(f"Certified exponent upper bounds: gates {float(gates):.9f}, space {float(memory):.9f}")


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def energy(x):
    return sum(a*a for a in x)


def verify_child_padding():
    p, root = 41, 3
    powers = [pow(root, i, p) for i in range(4)]
    def syndrome(x):
        return sum(a*b for a, b in zip(powers, x)) % p

    assert pow(root, 4, p) == p-1
    assert all(syndrome(x) for x in product(range(-2, 3), repeat=4) if 0 < energy(x) <= 6)
    for g in product((-1, 0, 1), repeat=4):
        if energy(g) != 2:
            continue
        labels = []
        for signs in product((-1, 1), repeat=2):
            sign = iter(signs)
            base = [(v+next(sign))//2 if v else 0 for v in g]
            for i, value in enumerate(g):
                if not value:
                    for padding in (-1, 1):
                        a = base.copy()
                        a[i] = padding
                        assert sum((2*u-v)**2 for u,v in zip(a,g)) == 6
                        labels.append(syndrome(a))
        assert len(labels) == len(set(labels)) == 16


def replay():
    p, powers = 17, (1, 2, 4, 8)
    leaf = [x for x in product(range(-1, 2), repeat=4) if energy(x) <= 1]
    def syndrome(x):
        return sum(a*b for a, b in zip(powers, x)) % p

    rng = Random(20261202)
    cases = raw_count = matched = duplicates = invalid = extended = 0
    for _ in range(128):
        A = rng.randrange(1, p)
        root_shift, *leaf_shifts = rng.choices(range(p), k=3)
        root_interval = set(range(rng.choice((4, 8, 17))))
        leaf_interval = set(range(rng.choice((3, 8, 17))))
        difference = {(g-a) % p for g in root_interval for a in leaf_interval}
        def key(x, side):
            return ((1-2*side)*A*syndrome(x) + root_shift) % p

        tables = []
        for side, shift in enumerate(leaf_shifts):
            signed = (1-2*side)*A
            tables.append(([x for x in leaf if (signed*syndrome(x)+shift) % p in leaf_interval],
                           [x for x in leaf if (signed*syndrome(x)+root_shift-shift) % p in difference]))

        records = sorted((key(add(a,b),side), side, add(a,b))
                         for side,(left,right) in enumerate(tables)
                         for a in left for b in right if key(add(a,b),side) in root_interval)
        if not records:
            continue
        expected = set()
        for a,b,c,d in product(*tables[0], *tables[1]):
            g,h = add(a,b),add(c,d)
            x = add(g,h)
            if (key(g,0) in root_interval and key(g,0) == key(h,1)
                    and max(energy(g),energy(h)) <= 2 and 0 < energy(x) <= 5):
                expected.add(x)

        width = rng.randint(1, 7)
        seen = set()
        for start in range(0,len(records),width):
            part = records[start:start+width]
            lo,hi = part[0][0],part[-1][0]
            full = [r for r in records if lo <= r[0] <= hi]
            extended += len(full)>len(part)
            groups = defaultdict(set)
            for k,side,g in full:
                if energy(g) <= 2:
                    duplicates += g in groups[k,side]
                    groups[k,side].add(g)
                else:
                    invalid += 1
            for k in range(lo,hi+1):
                for x,y in product(groups[k,0],groups[k,1]):
                    f = add(x,y)
                    if 0 < energy(f) <= 5:
                        assert syndrome(f) == 0
                        seen.add(f)
        assert seen == expected
        cases += 1
        raw_count += len(records)
        matched += len(seen)
    assert cases and matched and duplicates and invalid and extended
    print(f"{cases} nonempty trials, {raw_count} raw records, {matched} verified outputs; "
          f"{duplicates} duplicates and {invalid} energy rejections in expanded chunks.")


if __name__ == "__main__":
    verify_exponents()
    verify_child_padding()
    replay()
