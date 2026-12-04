"""Run the frozen degree-64 separate-site selector on the next three split primes."""

from collections import Counter, defaultdict
from itertools import count, islice

import independent_native_half_sites as separated
import native_separate_half_readings as native
import numpy as np
from flint import fmpz
from nonliteral_half_readings import templates


def inputs():
    candidates = count(1 + 128 * ((71000 + 127) // 128), 128)
    for p in islice((p for p in candidates if fmpz(p).is_prime()), 3):
        yield p, next(w for w in range(2, p) if pow(w, 64, p) == p - 1)


def independent_ground(p, root):
    """Fix one signed atom to +1 at site zero and join the remaining ≤4 in site order."""
    n = native.N
    weights = [pow(root, i, p) for i in range(n)]
    tables = [defaultdict(list) for _ in range(3)]
    for size, table in enumerate(tables):
        for row in native.terms(range(1, n), size):
            table[sum(v * weights[j] for j, v in row) % p].append(row)
    for cost in range(1, 6):
        ground = set()
        left_size = (cost - 1) // 2
        right = tables[cost - 1 - left_size]
        for key, left_rows in tables[left_size].items():
            for tail in right.get((-1 - key) % p, ()):
                for head in left_rows:
                    if head and tail and head[-1][0] >= tail[0][0]:
                        continue
                    ground.update(native.orbit(native.dense(((0, 1), *head, *tail), n)))
        # At four an isolated double has nonzero syndrome. At five also check
        # one double plus one unit, rotating the double to +2 at zero.
        if cost == 5:
            for j in range(1, n):
                for digit in (-1, 1):
                    if (2 + digit * weights[j]) % p == 0:
                        ground.update(
                            native.orbit(native.dense(((0, 2), (j, digit)), n))
                        )
        if ground:
            return cost, ground
    return None, set()


def run(p, root):
    anchors, _, trials = native.anchor_lanes(p, root)
    assert trials == 575424
    donors = templates(anchors, 16)
    theta = [pow(root, 2 * j, p) for j in native.EXP]
    powers = np.array(
        [[pow(t, j, p) for t in theta] for j in range(native.M)], dtype=np.int64
    )
    thresholds = [separated.site_count(e, p) for e in range(separated.CAP + 1)]
    bank = native.Bank(donors, prime=p, powers=powers)
    hits, disjoint, _, _, joins, records = separated.price(bank, root)
    grades = Counter(sum(x * x for x in f) for f in hits)
    print(
        "prime, root, anchors, bank, site cutoffs",
        p,
        root,
        len(anchors),
        len(donors),
        thresholds,
        flush=True,
    )
    print(
        "blind grades, half records, join visits",
        dict(sorted(grades.items())),
        records,
        sum(sum(counts.values()) for counts in joins),
        flush=True,
    )
    minimum, ground = independent_ground(p, root)
    recovered = {f for f in hits if sum(x * x for x in f) == minimum}
    assert recovered <= ground and hits == disjoint
    print(
        "minimum, recovered, all words, recovered/all signed orbits",
        minimum,
        len(recovered),
        len(ground),
        (len(recovered) // 128, len(ground) // 128),
        flush=True,
    )
    return p, root, len(anchors), len(donors), minimum, len(recovered), len(ground)


if __name__ == "__main__":
    results = [run(p, root) for p, root in inputs()]
    assert results == [
        (71809, 357, 125, 365, 4, 128, 128),
        (72577, 53, 139, 379, 5, 2816, 3200),
        (75521, 1158, 111, 350, 4, 128, 128),
    ]
