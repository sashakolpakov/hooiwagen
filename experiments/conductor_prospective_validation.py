"""Two predeclared degree-64 conductor validation protocols, run in order."""

import json
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
from time import monotonic

from conductor_subline_sieve import survivors
from flint import fmpq_poly, fmpz
from paired_subline_grade_five import price_shortlist
from two_anchor_grade_five import filter_tables, orbit, pure_five
from two_anchor_subline_renewal import (
    AUX,
    ETA,
    MODULUS,
    M,
    N,
    anchor_pool,
    determinant,
    independent_counts,
    invert,
    modular_anchors,
    modular_second,
    native,
    second_line,
    squared,
)

PANEL = (
    (79873, 2536),
    (80513, 649),
    (80897, 760),
    (81281, 12),
    (81409, 576),
    (82561, 713),
    (83969, 640),
    (84481, 2039),
)


def price(
    point, build, p, omega, banks, lights, axes, grades, stats, existence_only=False
):
    line = None
    found = defaultdict(set)

    def actual():
        nonlocal line
        if line is None:
            line = build()
            assert line is not None
            stats["exact lines"] += 1
        return line

    def take(word, grade):
        if native(word, p, omega):
            assert sum(map(squared, word)) == grade and not determinant(actual(), word)
            found[grade].add(True if existence_only else orbit(word))

    for j in (0, 1):

        def orient(x, y, j=j):
            return (y, x) if j else (x, y)

        a, b = point[j], point[1 - j]
        if not b and axes and not actual()[1 - j]:
            for g in grades:
                for h in axes.get(g, ()):
                    take(orient(h, fmpq_poly()), g)
        if a:
            slope = b * pow(a, -1, AUX) % AUX
        elif b or not actual()[j]:
            continue
        ratio = None
        for light, key, weight in lights:
            local = key * slope % AUX if a else None
            for g in grades:
                h = g - weight
                if h < weight:
                    continue
                assert 1 <= h <= 4
                if a:
                    stats["lookups"] += 1
                    if local not in banks[h]:
                        continue
                    stats["positive filters"] += 1
                if ratio is None:
                    v = actual()
                    ratio = v[1 - j] * invert(v[j]) % MODULUS
                    stats["exact ratios"] += 1
                other = light * ratio % MODULUS
                if other.denom() == 1 and squared(other) == h:
                    take(orient(light, other), g)
                    if existence_only and found[g]:
                        return found
    return found


def panel_row(p, omega, banks, lights):
    anchors, small = anchor_pool(p, omega)
    axes = defaultdict(list)
    for h in small + pure_five(p, omega):
        axes[int(squared(h))].append(h)
    forward, conjugate = (modular_anchors(anchors, t) for t in (ETA, -ETA))
    singles = defaultdict(set)
    single_counts = Counter()
    s_stats = Counter()
    for i, v in enumerate(anchors):
        hits = price(
            forward[i],
            lambda v=v: v,
            p,
            omega,
            banks,
            lights,
            axes,
            range(1, 6),
            s_stats,
        )
        for g, words in hits.items():
            singles[g].update(words)
            single_counts[g] += 1
    # Shell count only, without witnesses, determines which single-line prices qualify.
    counts = independent_counts(p, omega)
    mu = next((g for g, c in enumerate(counts, 1) if c), None)
    print(
        "single",
        p,
        omega,
        "anchors",
        len(anchors),
        "shell",
        counts,
        "minimum",
        mu,
        "single_hits",
        single_counts[mu],
        "single_orbits",
        len(singles[mu]),
        dict(s_stats),
        flush=True,
    )
    pair_counts = Counter()
    p_stats = Counter()
    all_pairs = set()
    if mu and not singles[mu]:
        for i, v in enumerate(anchors):
            for j, w in enumerate(anchors):
                if i == j:
                    pair_counts["singular"] += 1
                    continue
                den, point = modular_second(
                    forward[i], forward[j], conjugate[i], conjugate[j]
                )
                if not den and second_line(v, w) is None:
                    pair_counts["singular"] += 1
                    continue
                pair_counts["regular"] += 1
                hits = price(
                    point,
                    lambda v=v, w=w: second_line(v, w),
                    p,
                    omega,
                    banks,
                    lights,
                    axes,
                    [mu],
                    p_stats,
                )
                if hits[mu]:
                    pair_counts["hits"] += 1
                    all_pairs.update(hits[mu])
        assert pair_counts["regular"] + pair_counts["singular"] == len(anchors) ** 2
        print(
            "pair",
            p,
            dict(pair_counts),
            "orbits",
            len(all_pairs),
            dict(p_stats),
            flush=True,
        )
    need = mu is not None and not singles[mu] and not all_pairs
    print(
        "report",
        p,
        omega,
        len(anchors),
        mu,
        counts[mu - 1] // (2 * N) if mu else 0,
        single_counts[mu],
        len(singles[mu]),
        pair_counts["regular"],
        pair_counts["hits"],
        len(all_pairs),
        "need four-anchor" if need else "finished",
        flush=True,
    )
    pure_pair_orbits = sum(not any(w[::2]) or not any(w[1::2]) for w in all_pairs)
    values = (
        len(anchors),
        mu,
        counts[mu - 1] // (2 * N) if mu else 0,
        single_counts[mu],
        len(singles[mu]),
        pair_counts["regular"],
        pair_counts["hits"],
        len(all_pairs),
        pure_pair_orbits,
        s_stats["lookups"],
        p_stats["lookups"],
    )
    return need, mu, values


def fixed_panel(banks, lights):
    p = 78977
    needed = []
    expected = (
        (121, 4, 2, 2, 2, 0, 0, 0, 0, 16456, 0),
        (129, 5, 25, 3, 3, 0, 0, 0, 0, 17544, 0),
        (110, 5, 24, 1, 1, 0, 0, 0, 0, 14960, 0),
        (106, 4, 1, 0, 0, 11126, 245, 1, 1, 14416, 726231),
        (122, 4, 1, 3, 1, 0, 0, 0, 0, 16592, 0),
        (109, 4, 1, 2, 1, 0, 0, 0, 0, 14824, 0),
        (95, 4, 1, 1, 1, 0, 0, 0, 0, 12920, 0),
        (105, 4, 2, 1, 1, 0, 0, 0, 0, 14280, 0),
    )
    for (q, w), row in zip(PANEL, expected):
        p += 128
        while not fmpz(p).is_prime():
            p += 128
        assert q == p and w == next(k for k in range(2, q) if pow(k, N, q) == q - 1)
        need, mu, actual = panel_row(q, w, banks, lights)
        assert actual == row
        if need:
            needed.append((q, w, mu))
    print("stage_three_queue", needed, flush=True)
    assert not needed


def pure_count(prime, omega):
    """Count the energy-five even-axis words using labeled sums and their multiplicities."""
    powers = [pow(omega, 2 * j, prime) for j in range(M)]
    earlier, pairs = Counter(), Counter()
    normalized = 0
    for j in range(1, M):
        for k in range(j + 1, M):
            for sj, sk in product((-1, 1), repeat=2):
                normalized += pairs[(-1 - sj * powers[j] - sk * powers[k]) % prime]
        for key, count in earlier.items():
            pairs[(key + powers[j]) % prime] += count
            pairs[(key - powers[j]) % prime] += count
        earlier[powers[j]] += 1
        earlier[-powers[j] % prime] += 1
    distinct, rem = divmod(2 * M * normalized, 5)
    assert not rem
    doubles = 2 * M * sum((2 + s * v) % prime == 0 for v in powers[1:] for s in (-1, 1))
    return distinct + doubles


def earlier_menus(prime, omega, banks, lights):
    anchors, smaller_pure = anchor_pool(prime, omega)
    assert not smaller_pure
    front, back = (modular_anchors(anchors, t) for t in (ETA, -ETA))
    stats = Counter()
    singles = sum(
        bool(
            price(
                front[i],
                lambda v=v: v,
                prime,
                omega,
                banks,
                lights,
                {},
                [5],
                stats,
                True,
            ).get(5)
        )
        for i, v in enumerate(anchors)
    )
    print(
        "  anchors",
        len(anchors),
        "single_hits",
        singles,
        "single_cost",
        dict(stats),
        flush=True,
    )
    if singles:
        return None, (len(anchors), singles, None, None)

    stats = Counter()
    regular = hits = 0
    for i, v in enumerate(anchors):
        for j, w in enumerate(anchors):
            if i == j:
                continue
            den, point = modular_second(front[i], front[j], back[i], back[j])
            if not den and second_line(v, w) is None:
                continue
            regular += 1
            hits += bool(
                price(
                    point,
                    lambda v=v, w=w: second_line(v, w),
                    prime,
                    omega,
                    banks,
                    lights,
                    {},
                    [5],
                    stats,
                    True,
                ).get(5)
            )
    print(
        "  ordered_pairs",
        len(anchors) ** 2,
        "regular",
        regular,
        "pair_hits",
        hits,
        "pair_cost",
        dict(stats),
        flush=True,
    )
    return (None if hits else anchors), (len(anchors), singles, regular, hits)


def first_activation(banks, lights):
    log = []
    p = 84481
    for position in range(1, 49):
        p += 128
        while not fmpz(p).is_prime():
            p += 128
        omega = next(a for a in range(2, p) if pow(a, N, p) == p - 1)
        counts = independent_counts(p, omega)
        print("gate", position, p, omega, "counts", counts, flush=True)
        if any(counts[:4]) or not counts[4]:
            log.append((p, omega, tuple(counts), None, None))
            continue
        axis = pure_count(p, omega)
        print("  even_axis_words", axis, flush=True)
        if axis:
            log.append((p, omega, tuple(counts), axis, None))
            continue
        anchors, old = earlier_menus(p, omega, banks, lights)
        log.append((p, omega, tuple(counts), axis, old))
        if anchors is None:
            continue

        print(
            "first_four_anchor_activation", position, p, omega, len(anchors), flush=True
        )
        start = monotonic()

        def report(message):
            print(message, flush=True)

        verified = price_shortlist(survivors(anchors, report=report), p, omega)
        pool = set().union(*verified.values()) if verified else set()
        print(
            "activation_result",
            p,
            "verified_pairings",
            len(verified),
            "orbits",
            len(pool),
            "time",
            round(monotonic() - start, 2),
            flush=True,
        )
        return log, (p, omega, len(verified), len(pool))
    print("none_in_48", flush=True)
    return log, None


if __name__ == "__main__":
    banks, lights = filter_tables()
    fixed_panel(banks, lights)
    log, result = first_activation(banks, lights)
    assert len(log) == 48 and result is None
    encoded = json.dumps(log, separators=(",", ":")).encode()
    assert (
        sha256(encoded).hexdigest()
        == "f3b5b1eda2e5d64aa5ed1ec681f98d5717370508a0df0fc213f9eb6811d3b992"
    )
    print(
        "Both protocols verified, 8 fixed inputs and 48 stopped-scan inputs.",
        flush=True,
    )
