"""Native half-label selector with both physical slots lighter than all donors."""

from collections import defaultdict
from itertools import combinations

import numpy as np
from native_separate_half_readings import (
    CAP,
    EXP,
    POWERS,
    ROOT,
    Bank,
    M,
    P,
    anchor_lanes,
    classes,
    dense,
    orbit,
    original_shell,
    terms,
)


def half_catalog():
    words = np.array(
        [dense(s, M) for cost in range(4) for s in terms(range(M), cost)], dtype=np.int8
    )
    grades = np.sum(words.astype(np.int64) ** 2, axis=1)
    # Store just the modular readings of these concrete affordable physical words.
    vals = words.astype(np.int64) @ POWERS % P
    return words, grades, vals[:, 0].copy(), classes(vals)


def templates(halves, k):
    bank = [np.array(a, dtype=np.int64) for a in halves]
    for i, j in combinations(range(k), 2):
        for sign in (-1, 1):
            z = bank[i] + sign * bank[j]
            if int(z @ z) >= 4:
                bank.append(z)
    assert all(4 <= int(v @ v) <= 14 for v in bank)
    return bank


def join(bank, word, energy, native, chars, cutoff):
    masks = list(map(int, bank.masks(chars)))
    keep = [i for i, mask in enumerate(masks) if mask.bit_count() >= cutoff]
    buckets = defaultdict(list)
    for j in keep:
        buckets[int(energy[j]), -ROOT * int(native[j]) % P].append(j)
    out = set()
    visits = 0
    for i in keep:
        for e in range(min(3, CAP - int(energy[i])) + 1):
            for j in buckets.get((e, int(native[i])), ()):
                visits += 1
                if (masks[i] & masks[j]).bit_count() < cutoff:
                    continue
                v = tuple(int(h) for pair in zip(word[i], word[j]) for h in pair)
                assert 0 < sum(h * h for h in v) <= CAP
                assert sum(h * pow(ROOT, i, P) for i, h in enumerate(v)) % P == 0
                out.add(v)
    return out, len(keep), visits


def detail(word, donors):
    reads = classes(np.asarray(donors) @ POWERS % P)
    slots = classes(np.asarray((word[::2], word[1::2])) @ POWERS % P)
    own = [(reads == half[None, :]) for half in slots]
    common = np.logical_and(own[0].any(axis=0), own[1].any(axis=0))
    # Verify independently of the two per-lane maxima that no template serves both lanes at one site.
    assert not np.any(own[0] & own[1])
    single = [int(np.sum(table & common[None, :], axis=1).max()) for table in own]
    return [EXP[j] for j in np.flatnonzero(common)], single


def run():
    a, _, tried = anchor_lanes()
    assert len(a) == len({tuple(w) for w in a}) and tried == 575424
    w, energy, native, chars = half_catalog()
    assert len(w) == 41729
    required = next(h for h in range(1, M + 1) if P ** (2 * h) > (9 * 3) ** M)
    assert required == 5
    first = None
    for k in (1, 2, 4, 8, 16):
        donors = templates(a, k)
        bank = Bank(donors)
        out, keep, visits = join(bank, w, energy, native, chars, required)
        winners = {min(orbit(v)) for v in out}
        print(
            "prefix, raw templates, widths, kept words, native joins, returns, orbits",
            k,
            len(donors),
            (min(bank.widths()), max(bank.widths())),
            keep,
            visits,
            len(out),
            len(winners),
        )
        if winners:
            first = (k, donors, bank, out, winners)
            break
    assert first is not None
    k, donors, bank, out, winners = first
    assert k == 16 and len(winners) == 4 and len(out) == 512
    out6, keep6, visits6 = join(bank, w, energy, native, chars, 6)
    print(
        "six-site original radius control",
        keep6,
        visits6,
        len(out6),
        len({min(orbit(v)) for v in out6}),
    )
    # Every finite word returned above was verified before the full original shell below.
    ground = original_shell()
    assert winners <= set(ground) and len(ground) == 21
    for v in sorted(winners):
        sites, counts = detail(v, donors)
        assert min(orbit(v[::2])) not in bank.global_halves
        assert min(orbit(v[1::2])) not in bank.global_halves
        print(
            "orbit, sites, maximum matched sites by one donor with local rotations per slot",
            [(i, c) for i, c in enumerate(v) if c],
            sites,
            counts,
        )


if __name__ == "__main__":
    run()
