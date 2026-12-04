"""Blind half-word join, then an independent orbit audit at degree 64."""

from collections import Counter, defaultdict
from itertools import combinations, product

import numpy as np
from flint import fmpz, fmpz_mat

N, M, P, ROOT = 64, 32, 70657, 315
CAP, REQUIRED = 5, 6
EXP = tuple(range(1, 2 * M, 2))
THETA = [pow(ROOT, 2 * j, P) for j in EXP]
POWERS = np.array([[pow(t, j, P) for t in THETA] for j in range(M)], dtype=np.int64)


def terms(sites, size):
    for support in combinations(sites, size):
        for signs in product((-1, 1), repeat=size):
            yield tuple(zip(support, signs))


def dense(signed, n):
    word = [0] * n
    for i, s in signed:
        word[i] = s
    return word


def orbit(word):
    word = tuple(map(int, word))
    for _ in range(len(word)):
        yield word
        yield tuple(-v for v in word)
        word = (-word[-1],) + word[:-1]


def anchor_lanes(prime=P, root=ROOT):
    """Native energy-six pairs (a,1-Y^d), checked before reading lower shells."""
    values = [pow(root, 2 * i, prime) for i in range(M)]
    slots = {-root * (1 - values[d]) % prime: d for d in range(1, M // 2 + 1)}
    assert len(slots) == M // 2
    source, tried = [], 0

    def check(row):
        nonlocal tried
        tried += 1
        key = sum(s * values[i] for i, s in row) % prime
        if key in slots:
            source.append((dense(row, M), dense(((0, 1), (slots[key], -1)), M)))

    for j in range(M):
        for s in (-2, 2):
            check(((j, s),))
    for row in terms(range(M), 4):
        check(row)
    assert tried == 575424
    return [a for a, b in source], [b for a, b in source], tried


def classes(values, prime=P):
    values = np.asarray(values, dtype=np.int64)
    for _ in range(6):
        values = values * values % prime
    return values


class Bank:
    def __init__(self, rows, prime=P, powers=POWERS):
        self.prime = prime
        self.powers = powers
        values = (np.asarray(rows, dtype=np.int64) @ powers) % prime
        chars = classes(values, prime)
        self.labels = [np.unique(chars[:, i]) for i in range(M)]
        self.global_halves = {min(orbit(v)) for v in rows}

    def widths(self):
        return [
            64 * (len(labels) - int(0 in labels)) + int(0 in labels)
            for labels in self.labels
        ]

    def masks(self, chars):
        bits = np.empty(chars.shape, dtype=np.uint64)
        for i, labels in enumerate(self.labels):
            bits[:, i] = np.isin(chars[:, i], labels)
        return bits @ (np.uint64(1) << np.arange(M, dtype=np.uint64))


def blind_join(even, odd):
    # Physical words of energy <=3 have unit digits of distinct support.
    half = np.array(
        [dense(row, M) for e in range(4) for row in terms(range(M), e)], dtype=np.int8
    )
    costs = np.sum(half.astype(np.int64) ** 2, axis=1)
    evals = []
    even_masks = []
    odd_masks = []
    for start in range(0, len(half), 2048):
        values = half[start : start + 2048].astype(np.int64) @ POWERS % P
        cs = classes(values)
        evals.extend(map(int, values[:, 0]))
        even_masks.extend(map(int, even.masks(cs)))
        odd_masks.extend(map(int, odd.masks(cs)))
    assert len(half) == 41729

    def join(cutoff):
        labels = []
        winners = set()
        for left, right in ((even_masks, odd_masks), (odd_masks, even_masks)):
            buckets = defaultdict(list)
            lkeep = [i for i, mask in enumerate(left) if mask.bit_count() >= cutoff]
            rkeep = [i for i, mask in enumerate(right) if mask.bit_count() >= cutoff]
            for j in rkeep:
                buckets[(int(costs[j]), (-ROOT * evals[j]) % P)].append(j)
            joins = 0
            accepted = 0
            by_grade = Counter()
            for i in lkeep:
                a = int(costs[i])
                for b in range(min(3, CAP - a) + 1):
                    if a + b == 0:
                        continue
                    for j in buckets.get((b, evals[i]), ()):
                        joins += 1
                        if (left[i] & right[j]).bit_count() < cutoff:
                            continue
                        word = tuple(
                            int(v) for pair in zip(half[i], half[j]) for v in pair
                        )
                        assert sum(v * v for v in word) == a + b
                        assert (
                            sum(v * pow(ROOT, k, P) for k, v in enumerate(word)) % P
                            == 0
                        )
                        by_grade[(a, b)] += 1
                        accepted += 1
                        winners.add(word)
            labels.append((len(lkeep), len(rkeep), joins, accepted, dict(by_grade)))
        return winners, labels

    split_cutoff = next(t for t in range(1, M + 1) if P ** (2 * t) > (9 * 3) ** M)
    return join(REQUIRED), join(split_cutoff), len(half), split_cutoff


def original_shell():
    """Independent normalized +/-1 and +/-2 enumeration through five."""
    power = [pow(ROOT, j, P) for j in range(N)]
    for e in range(1, 5):
        for row in terms(range(1, N), e - 1):
            assert (1 + sum(s * power[i] for i, s in row)) % P
    assert all((2 + s * power[i]) % P for i in range(1, N) for s in (-1, 1))
    # An isolated +/-2 digit also has nonzero syndrome.
    pairs = defaultdict(list)
    representatives = set()
    normalized = 0
    for j in range(1, N):
        for k in range(j + 1, N):
            for a, b in product((-1, 1), repeat=2):
                key = (-1 - a * power[j] - b * power[k]) % P
                for first in pairs.get(key, ()):
                    word = dense(((0, 1), *first, (j, a), (k, b)), N)
                    representatives.add(min(orbit(word)))
                    normalized += 1
        for i in range(1, j):
            for a, b in product((-1, 1), repeat=2):
                pairs[(a * power[i] + b * power[j]) % P].append(((i, a), (j, b)))
    assert normalized == 5 * len(representatives) == 105
    return sorted(representatives)


def native_lll(sites):
    size = len(sites)
    row = [[0] * size for _ in range(size)]
    pivot = pow(ROOT, -sites[-1], P)
    for j in range(size - 1):
        row[j][j] = 1
        row[j][-1] = -pow(ROOT, sites[j], P) * pivot % P
    row[-1][-1] = P
    red = fmpz_mat(row).lll(delta=0.75, eta=0.51, gram="exact")
    out = np.zeros((size, N), dtype=np.int64)
    out[:, sites] = np.asarray(red.tolist(), dtype=np.int64)
    return list(out)


def longer_lll():
    full = native_lll(list(range(N)))
    reference = min(int(w @ w) for w in full)
    full = [w for w in full if int(w @ w) > reference]
    restricted = []
    for degree in (4, 8, 16):
        step = N // degree
        for gap in range(1, step // 2 + 1, 2):
            sites = sorted(set(range(0, N, step)) | set(range(gap, N, step)))
            restricted.extend(w for w in native_lll(sites) if int(w @ w) > reference)
    assert (reference, len(full), len(restricted)) == (5, 61, 96)
    return [w[a::2] for w in full for a in (0, 1)], [
        w[a::2] for w in restricted for a in (0, 1)
    ]


def audit(ground, left, right):
    hist = Counter()
    exact = Counter()
    masks = []
    for word in ground:
        slot = [tuple(word[k::2]) for k in (0, 1)]
        values = np.asarray(slot, dtype=np.int64) @ POWERS % P
        l = left.masks(classes(values))
        r = right.masks(classes(values))
        options = [int(l[a] & r[1 - a]) for a in (0, 1)]
        a = max(range(2), key=lambda a: options[a].bit_count())
        mask = options[a]
        hist[mask.bit_count()] += 1
        masks.append((mask, a))
        if mask.bit_count() >= REQUIRED:
            fits = (
                min(orbit(slot[a])) in left.global_halves,
                min(orbit(slot[1 - a])) in right.global_halves,
            )
            exact[sum(fits)] += 1
    return hist, exact, masks


def main():
    assert fmpz(P).is_prime() and pow(ROOT, N, P) == P - 1
    assert P ** (2 * (REQUIRED - 1)) <= (9 * CAP) ** M < P ** (2 * REQUIRED)
    a, b, tried = anchor_lanes()
    A, C = Bank(a), Bank(b)
    print("anchor trials, anchors", tried, len(a))
    print(
        "unsigned quotient classes and literal per-site widths",
        [
            (
                min(map(len, k.labels)),
                max(map(len, k.labels)),
                min(k.widths()),
                max(k.widths()),
            )
            for k in (A, C)
        ],
    )
    # This entire search runs before the ordinary-LLL donors and unrestricted ground audit.
    (hits, charges), (split_hits, split_charges), words, split_cutoff = blind_join(A, C)
    print(
        "blind half words, prices per word, directions (retained L/R, joins, admitted, splits)",
        words,
        2,
        charges,
    )
    orbits = {min(orbit(v)) for v in hits}
    print(
        "blind physical returns, orbits, representative",
        len(hits),
        len(orbits),
        [tuple((j, c) for j, c in enumerate(f) if c) for f in sorted(orbits)],
    )
    assert len(orbits) == 1 and len(hits) == 128
    split_orbits = {min(orbit(v)) for v in split_hits}
    print(
        "split energy <=3 cutoff, charges, physical words, orbits",
        split_cutoff,
        split_charges,
        len(split_hits),
        len(split_orbits),
    )
    assert split_cutoff == 5 and len(split_orbits) == 3 and len(split_hits) == 384
    former_three = [
        ((0, -1), (1, -1), (11, 1), (15, -1), (25, -1)),
        ((0, -1), (2, 1), (17, -1), (23, -1), (45, -1)),
        ((0, -1), (5, -1), (11, 1), (53, -1), (57, 1)),
    ]
    assert orbits.isdisjoint({min(orbit(dense(w, N))) for w in former_three})
    full, restricted = longer_lll()
    everything = Bank(a + b + full + restricted)
    configurations = [
        ("anchor A/C", A, C),
        ("long LLL full/restricted", Bank(full), Bank(restricted)),
        ("all LLL", Bank(full + restricted), Bank(full + restricted)),
        ("all pools", everything, everything),
    ]
    ground = original_shell()
    assert orbits <= split_orbits <= set(ground)
    lex = max((v for w in ground for v in orbit(w)), key=lambda v: v[::-1])
    print("independent original minimum and orbits", CAP, len(ground))
    for name, l, r in configurations:
        h, exact, masks = audit(ground, l, r)
        _, _, one = audit([lex], l, r)
        mask, a0 = one[0]
        widths = [x * y for x, y in zip(l.widths(), r.widths())]
        print(
            name,
            "literal pair widths",
            min(widths),
            max(widths),
            "shared-pair histogram",
            sorted(h.items()),
            "passing",
            sum(v for k, v in h.items() if k >= REQUIRED),
            "number of literal global physical halves among passers",
            sorted(exact.items()),
            "lex orbit matched exponents",
            [EXP[i] for i in range(M) if mask >> i & 1],
            "lex orientation",
            a0,
        )
    lex_terms = tuple((j, v) for j, v in enumerate(lex) if v)
    print("lex word", lex_terms)
    assert lex_terms == ((9, 1), (13, -1), (23, -1), (62, 1), (63, 1))
    h, exact, masks = audit(ground, A, C)
    print(
        "anchor-only winning pair exponents",
        [
            [EXP[i] for i in range(M) if mask >> i & 1]
            for mask, _ in masks
            if mask.bit_count() >= REQUIRED
        ],
    )


if __name__ == "__main__":
    main()
