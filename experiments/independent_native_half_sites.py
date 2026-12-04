"""Blind distinct-site half decoding with unequal budgets and transferred native residue."""

from collections import Counter, defaultdict
from itertools import combinations, islice, product

import numpy as np
from native_separate_half_readings import (
    CAP,
    POWERS,
    ROOT,
    Bank,
    M,
    P,
    anchor_lanes,
    classes,
    orbit,
    original_shell,
)
from nonliteral_half_readings import templates


def site_count(energy, prime=P):
    if energy == 0:
        return 0
    return next(h for h in range(1, M + 1) if prime ** (2 * h) > (4 * energy) ** M)


SITES = [site_count(e) for e in range(CAP + 1)]


def batches():
    """Each mixed half through energy four; temporary evaluation arrays are chunked."""
    for e in range(1, 5):
        signs = np.array(list(product((-1, 1), repeat=e)), dtype=np.int8)
        supports = combinations(range(M), e)
        while chunk := list(islice(supports, 128)):
            ix = np.array(chunk)
            block = np.zeros((len(chunk), len(signs), M), dtype=np.int8)
            rows = np.arange(len(chunk))[:, None]
            patterns = np.arange(len(signs))[None, :]
            for j in range(e):
                block[rows, patterns, ix[:, j, None]] = signs[None, :, j]
            yield e, block.reshape((-1, M))
    doubles = np.eye(M, dtype=np.int8) * 2
    yield 4, np.vstack((doubles, -doubles))


def build_catalog(bank):
    words, grades, native, flags = [], [], [], []
    counters = Counter()
    for e, block in batches():
        values = block.astype(np.int64) @ bank.powers % bank.prime
        masks = bank.masks(classes(values, bank.prime))
        words.append(block)
        grades.append(np.full(len(block), e, dtype=np.int8))
        native.append(values[:, 0].copy())
        flags.append(masks)
        counters[e] += len(block)
    assert dict(counters) == {1: 64, 2: 1984, 3: 39680, 4: 575424}
    return (
        np.vstack(words),
        np.concatenate(grades),
        np.concatenate(native),
        np.concatenate(flags),
    )


def price(bank, root=ROOT):
    prime = bank.prime
    thresholds = [site_count(e, prime) for e in range(CAP + 1)]
    word, energy, values, flags = build_catalog(bank)
    native = list(map(int, values))
    masks = list(map(int, flags))
    grade = list(map(int, energy))
    first = defaultdict(list)
    second = defaultdict(list)
    seconds = Counter()
    for i, (mask, e) in enumerate(zip(masks, grade)):
        if mask.bit_count() >= thresholds[e]:
            first[e].append(i)
        # The native place is bit zero. It cannot pay an additional donor site.
        if (mask >> 1).bit_count() >= thresholds[e] - 1:
            second[(e, native[i])].append(i)
            seconds[e] += 1
    winners, disjoint = set(), set()
    counts = []
    for first_slot, factor in ((0, -pow(root, -1, prime) % prime), (1, -root % prime)):
        joins = Counter()
        for e1 in range(1, 5):
            for e2 in range(1, min(4, CAP - e1) + 1):
                for i in first[e1]:
                    wanted = factor * native[i] % prime
                    for j in second.get((e2, wanted), ()):
                        even, odd = (i, j) if first_slot == 0 else (j, i)
                        v = tuple(
                            int(x) for pair in zip(word[even], word[odd]) for x in pair
                        )
                        assert sum(x * x for x in v) == grade[even] + grade[odd]
                        assert (
                            sum(x * pow(root, k, prime) for k, x in enumerate(v))
                            % prime
                            == 0
                        )
                        winners.add(v)
                        joins[(grade[even], grade[odd])] += 1
                        # Stronger optional control: even the native place given to the
                        # second lane is unavailable to the first lane's chosen subset.
                        a, b = masks[i] >> 1, masks[j] >> 1
                        if (
                            a.bit_count() >= thresholds[e1]
                            and b.bit_count() >= thresholds[e2] - 1
                            and (a | b).bit_count()
                            >= thresholds[e1] + thresholds[e2] - 1
                        ):
                            disjoint.add(v)
        counts.append(dict(sorted(joins.items())))
    first_counts = {e: len(first[e]) for e in range(1, 5)}
    return (
        winners,
        disjoint,
        first_counts,
        dict(sorted(seconds.items())),
        counts,
        len(word),
    )


def run():
    assert SITES == [0, 2, 3, 4, 4, 5]
    a, _, trials = anchor_lanes()
    assert len(a) == 129 and trials == 575424
    results = {}
    print("thresholds through energy five", SITES, flush=True)

    def execute(prefix):
        donors = templates(a, prefix)
        bank = Bank(donors)
        hits, disjoint, first_counts, second_counts, joins, records = price(bank)
        hit_orbits = {min(orbit(v)) for v in hits}
        strict_orbits = {min(orbit(v)) for v in disjoint}
        print(
            "prefix, templates, halfwords, first retained by grade, transferred second retained",
            prefix,
            len(donors),
            records,
            first_counts,
            second_counts,
            flush=True,
        )
        print(
            "even-first and odd-first native joins by (even energy,odd energy)",
            joins,
            flush=True,
        )
        print(
            "physical words, orbits, stronger strictly disjoint words and orbits",
            len(hits),
            len(hit_orbits),
            len(disjoint),
            len(strict_orbits),
            flush=True,
        )
        results[prefix] = hit_orbits
        return bool(hit_orbits)

    # The search schedule stops at its first occupied prefix. The final fixed bank
    # is a distinct comparison taken from the previous common-site run.
    for prefix in (1, 2):
        if execute(prefix):
            break
    execute(16)
    # Independent original-shell enumeration only AFTER both blind searches.
    ground = original_shell()
    assert len(ground) == 21
    assert set(results) == {1, 16}
    assert len(results[1]) == 12 and results[1] <= set(ground)
    assert results[16] == set(ground)
    print(
        "independent original orbit checks", [(k, len(v)) for k, v in results.items()]
    )
    for k, bank_orbits in results.items():
        ids = [i for i, v in enumerate(ground) if v in bank_orbits]
        print("prefix, signed-orbit indices", k, ids)
    old_common = set()
    bank16 = Bank(templates(a, 16))
    for f in ground:
        halves = np.asarray((f[::2], f[1::2]), dtype=np.int64)
        if max(int(h @ h) for h in halves) > 3:
            continue
        left, right = map(int, bank16.masks(classes(halves @ POWERS % P)))
        if (left & right).bit_count() >= 5:
            old_common.add(f)
    assert len(old_common) == 4
    print(
        "new compared with earlier five-common-site rule",
        [(k, len(v - old_common)) for k, v in results.items()],
    )


if __name__ == "__main__":
    run()
