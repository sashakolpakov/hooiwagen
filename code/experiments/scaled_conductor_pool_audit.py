"""Measure scaled conductor-table coverage of one certified native minimum."""

from dataclasses import dataclass

import numpy as np
from lower_field_quotient_moves import native_rows, norm_sq, rotate, verify_empty

N = 64
M = N // 2
P = 110849
OMEGA = 1416
CYCLE_LENGTH = M // 2
LAGS = (1, 3, 5, 7)


def split_exponents():
    return [
        initial * pow(5, j, 2 * M) % (2 * M)
        for initial in (1, 3)
        for j in range(CYCLE_LENGTH)
    ]


def power_matrix(points, degree):
    return np.array(
        [[pow(int(t), j, P) for t in points] for j in range(degree)], dtype=np.int64
    )


def readings(rows, exponents):
    roots = np.array([pow(OMEGA, e, P) for e in exponents], dtype=np.int64)
    theta = roots**2 % P
    plus = power_matrix(theta, M)
    minus = power_matrix(-theta, M)
    iota = np.array([pow(int(t), M // 2, P) for t in theta], dtype=np.int64)
    a = rows[:, ::2] @ plus % P
    b = rows[:, 1::2] @ plus % P
    ta = rows[:, ::2] @ minus % P
    tb = rows[:, 1::2] @ minus % P
    u = (a * ta + iota * theta % P * (b * tb % P)) % P
    v = ((a * tb + b * ta + iota * ((a * tb - b * ta) % P)) % P * ((P + 1) // 2)) % P
    # Independently evaluate f(X) f(iX) at both square roots of every site.
    for x in (roots, -roots):
        fx = rows @ power_matrix(x, N) % P
        f_ix = rows @ power_matrix(iota * x % P, N) % P
        assert np.array_equal(fx * f_ix % P, (u + ((1 + iota) * x % P) * v) % P)
    return u, v


def make_pools():
    full = native_rows(N, P, OMEGA, list(range(N)))
    cap = min(map(norm_sq, full))
    full = np.stack([v for v in full if norm_sq(v) > cap])
    restricted = []
    for degree in (4, 8, 16):
        step = N // degree
        for gap in range(1, step // 2 + 1, 2):
            sites = sorted(set(range(0, N, step)) | set(range(gap, N, step)))
            rows = native_rows(N, P, OMEGA, sites)
            restricted.extend(v for v in rows if norm_sq(v) > cap)
    restricted = np.stack(restricted)
    combined = np.vstack((full, restricted))
    assert (cap, len(full), len(restricted)) == (5, 45, 96)
    pools = [
        ("full", full),
        ("restricted", restricted),
        ("combined", combined),
        (
            "combined plus X times first full donor",
            np.vstack((combined, rotate(full[0], 1))),
        ),
        (
            "restricted plus X times each donor",
            np.vstack((restricted, np.stack([rotate(v, 1) for v in restricted]))),
        ),
        (
            "combined plus X times each donor",
            np.vstack((combined, np.stack([rotate(v, 1) for v in combined]))),
        ),
    ]
    return cap, pools


def site_tables(u, v, mode):
    tables = []
    for us, vs in zip(u.T, v.T):
        if mode == "single":
            pairs = [(int(a), int(b)) for a, b in zip(us, vs) if a and b]
            entries = [a * pow(b, -1, P) % P for a, b in pairs]
        else:
            numerators = np.unique(us[us != 0])
            denominators = np.unique(vs[vs != 0])
            inverses = np.array(
                [pow(int(b), -1, P) for b in denominators], dtype=np.int64
            )
            entries = (numerators[:, None] * inverses[None, :] % P).ravel()
        tables.append(np.unique(entries).astype(np.int64))
    return tables


@dataclass
class CycleResult:
    best: list
    unscaled: list
    scales: list
    starts: list
    unscaled_sites: int
    max_sites: int


def count_starts(mask, lag):
    shift = ((mask >> lag) | (mask << (CYCLE_LENGTH - lag))) & ((1 << CYCLE_LENGTH) - 1)
    return (mask & shift).bit_count()


def fit_cycle(tables, target):
    # A match requires list entry = scale * target. No other nonzero scale
    # can cover any site. Store only the scales proposed by the local ratios.
    nominations = [entry * pow(int(z), -1, P) % P for entry, z in zip(tables, target)]
    lengths = [len(site) for site in nominations]
    scales, index = np.unique(np.concatenate(nominations), return_inverse=True)
    masks = np.zeros(len(scales), dtype=np.uint32)
    bits = np.repeat(1 << np.arange(CYCLE_LENGTH, dtype=np.uint32), lengths)
    np.bitwise_or.at(masks, index, bits)
    words = [int(mask) for mask in masks]
    one = np.searchsorted(scales, 1)
    unit_mask = words[one] if one < len(scales) and scales[one] == 1 else 0
    best, unscaled, chosen, all_starts = [], [], [], []
    for lag in LAGS:
        counts = [count_starts(mask, lag) for mask in words]
        position = int(np.argmax(counts))
        scale = int(scales[position])
        matches = [(int(z) * scale % P) in table for z, table in zip(target, tables)]
        starts = [
            j
            for j in range(CYCLE_LENGTH)
            if matches[j] and matches[(j + lag) % CYCLE_LENGTH]
        ]
        assert len(starts) == counts[position]
        best.append(len(starts))
        unscaled.append(count_starts(unit_mask, lag))
        chosen.append(scale)
        all_starts.append(starts)
    return CycleResult(
        best,
        unscaled,
        chosen,
        all_starts,
        unit_mask.bit_count(),
        max(mask.bit_count() for mask in words),
    )


def main():
    exponents = split_exponents()
    cap, pools = make_pools()
    assert pow(OMEGA, N, P) == P - 1
    assert set(exponents) == set(range(1, 2 * M, 2))
    f = np.zeros(N, dtype=np.int64)
    f[[4, 19, 24, 25, 33]] = [1, -1, -1, 1, -1]
    assert norm_sq(f) == cap
    assert sum(int(v) * pow(OMEGA, j, P) for j, v in enumerate(f)) % P == 0
    half_words = verify_empty(N, P, OMEGA, cap - 1)
    threshold = 1
    while P**threshold <= cap ** (4 * M):
        threshold += 1
    assert threshold == 18
    u, v = readings(f[None, :], exponents)
    assert np.all(u) and np.all(v)
    target = np.array([int(a) * pow(int(b), -1, P) % P for a, b in zip(u[0], v[0])])
    print(
        "Native minimum",
        cap,
        "half-words in lower-shell check",
        half_words,
        "regular nonzero target sites",
        len(target),
        "required crossings",
        threshold,
    )
    print("Lags", LAGS, "site indices on each cycle run from 0 to 15")
    expected_scaled = [(1, 5), (1, 10), (2, 17), (2, 18), (1, 18), (2, 26)]
    for (name, pool), maxima in zip(pools, expected_scaled):
        u, v = readings(pool, exponents)
        for mode, expected in zip(("single", "mixed"), maxima):
            tables = site_tables(u, v, mode)
            cycles = [
                fit_cycle(
                    tables[start : start + CYCLE_LENGTH],
                    target[start : start + CYCLE_LENGTH],
                )
                for start in (0, CYCLE_LENGTH)
            ]
            totals = [a + b for a, b in zip(cycles[0].best, cycles[1].best)]
            unscaled = [a + b for a, b in zip(cycles[0].unscaled, cycles[1].unscaled)]
            assert max(totals) == expected
            sizes = list(map(len, tables))
            print(
                name,
                mode,
                "donors",
                len(pool),
                "min/max list",
                (min(sizes), max(sizes)),
                "unscaled sites",
                [c.unscaled_sites for c in cycles],
                "max scaled sites",
                [c.max_sites for c in cycles],
                "crossings scaled",
                totals,
                "unscaled",
                unscaled,
            )
            if mode == "mixed" and max(totals) >= threshold:
                lag_index = totals.index(max(totals))
                print(
                    "  lag",
                    LAGS[lag_index],
                    "list/target scales",
                    [c.scales[lag_index] for c in cycles],
                    "crossing starts",
                    [c.starts[lag_index] for c in cycles],
                )


if __name__ == "__main__":
    main()
