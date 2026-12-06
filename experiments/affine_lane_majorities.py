"""Exact three-reference Gaussian majority fibers, with one arbitrary exceptional lane."""

from itertools import combinations, product
from math import isqrt

from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from paired_foreign_views import ball

ZERO = (0, 0)


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def physical(lanes):
    return tuple(x for plane in zip(*lanes) for x in plane)


def blocks(word):
    b = len(word) // 2
    return tuple(zip(word[:b], word[b:]))


def pair_offsets(refs):
    """Two edges of a connected supplier graph fix both relative translations."""
    x, y, z = refs
    xy = {sub(a, b) for a, b in zip(x, y)}
    xz = {sub(a, c) for a, c in zip(x, z)}
    yz = {sub(b, c) for b, c in zip(y, z)}
    return (
        {(v, w) for v in xy for w in xz}
        | {(v, add(v, diff)) for v in xy for diff in yz}
        | {(sub(w, diff), w) for w in xz for diff in yz}
    )


def majority_pattern(refs, dy, dz):
    result = []
    for x, y, z in zip(*refs):
        y = add(y, dy)
        z = add(z, dz)
        result.append(x if x == y or x == z else y if y == z else None)
    return tuple(result)


def select(n, p, omega, cap):
    lane_count = n // 2
    theta = pow(omega, lane_count, p)
    options = [
        (a, b) for a, b in product(range(-isqrt(cap), isqrt(cap) + 1), repeat=2)
        if a * a + b * b <= cap
    ]
    rows = [w for w in reduce_rows(native_basis(n, p, omega), 0.75) if energy(w) > cap][:6]
    refs = [blocks([s * v for v in w]) for w in rows for s in (1, -1)]
    powers = [pow(omega, j, p) for j in range(lane_count)]
    replacements = [{} for _ in powers]

    def value(z):
        return z[0] + theta * z[1]

    for j, pw in enumerate(powers):
        for z in options:
            replacements[j].setdefault(value(z) * pw % p, []).append(z)

    def complete(pattern, shifted):
        hits = set()
        holes = [j for j, v in enumerate(pattern) if v is None]
        if len(holes) > 1:
            return hits
        for skip in holes or range(lane_count):
            first = int(skip == 0)
            anchor = pattern[first]
            translations = [sub(z, anchor) for z in options] if shifted else [ZERO]
            raw = sum(pw * value(z) for j, (pw, z) in enumerate(zip(powers, pattern)) if j != skip)
            slope = sum(powers) - powers[skip]
            for t in translations:
                need = (-raw - slope * value(t)) % p
                for z in replacements[skip].get(need, ()):
                    word = physical([z if j == skip else add(v, t) for j, v in enumerate(pattern)])
                    if 0 < energy(word) <= cap:
                        assert evaluate(word, omega, p) == 0
                        hits.add(word)
        return hits

    ordinary, single, joint = set(), set(), set()
    for ref in refs:
        single.update(complete(ref, True))
    joint.update(single)
    settings = 0
    for triple in combinations(refs, 3):
        base = majority_pattern(triple, ZERO, ZERO)
        ordinary.update(complete(tuple(ZERO if z is None else z for z in base), False))
        for dy, dz in pair_offsets(triple):
            settings += 1
            joint.update(complete(majority_pattern(triple, dy, dz), True))
    return refs, ordinary, single, joint, settings


def fits(word, refs):
    target = blocks(word)
    masks = []
    for ref in refs:
        offsets = {}
        for j, (z, a) in enumerate(zip(target, ref)):
            t = sub(z, a)
            offsets[t] = offsets.get(t, 0) | (1 << j)
        masks.append(tuple(offsets.values()))
    needed = len(target) - 1
    if any(v.bit_count() >= needed for options in masks for v in options):
        return True
    return any(
        ((a & b) | (a & c) | (b & c)).bit_count() >= needed
        for triple in combinations(masks, 3) for a, b, c in product(*triple)
    )


def main():
    n, p, omega, cap = 8, 577, 27, 6
    refs, base, single, joint, settings = select(n, p, omega, cap)
    # Independent audit after the search, including all true words through the cap.
    all_native = {
        tuple(w) for w in ball(n, cap)
        if any(w) and evaluate(w, omega, p) == 0
    }
    assert min(map(energy, all_native)) == cap and len(all_native) == 16
    assert joint == {w for w in all_native if fits(w, refs)}
    assert len(joint) == 2 and not single and not base
    print(f"n={n} p={p} signed_refs={len(refs)} relative settings={settings}")
    print(f"untranslated triples={len(base)} shifted singles={len(single)} "
          f"shifted triples={len(joint)} original minima={len(all_native)}")
    print(f"squared minimum={cap}, recovered {min(joint)}")


if __name__ == "__main__":
    main()
