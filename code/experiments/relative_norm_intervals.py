"""Price short occupied intervals in an acquired circular-unit parity chart.

Run: python3 experiments/relative_norm_intervals.py
Requires python-flint and the fplll executable. The default reruns the deformed
lower-degree search, which selects its source by obtaining a native word from
the source's norm modulo eight. Only the resulting lower norm enters the
interval search. Its coverage and counts are conditional on that source.
"""
import argparse
import json
from collections import Counter
from itertools import product
from time import perf_counter

from deformed_lower_norm import run as acquire_source
from folded_anchor_windows import energy, evaluate
from relative_norm_affine_orbit import parity_charts
from relative_norm_digits import affine_words, magnitude_words, solve_binary
from relative_norm_unit_orbit import valuation


def rotate_bits(word, shift, n):
    shift %= n
    return ((word << shift) | (word >> (n - shift))) & ((1 << n) - 1)


def combine(columns, indices):
    result = 0
    while indices:
        bit = indices & -indices
        result ^= columns[bit.bit_length() - 1]
        indices ^= bit
    return result


def price_intervals(base, columns, n, v, budget, nullity_cap):
    """Fix both occupied endpoints and every digit outside each cyclic interval."""
    full = (1 << n) - 1
    masks = set()
    nullities = Counter()
    intervals = inconsistent = skipped = enumerated = 0
    for width in range(n):
        if 2 * width >= n + v:
            break
        for start in range(n):
            intervals += 1
            inside = rotate_bits((1 << (width + 1)) - 1, start, n)
            endpoints = rotate_bits(1 | (1 << width), start, n)
            fixed = (full ^ inside) | endpoints
            solved = solve_binary([x & fixed for x in columns], (base ^ endpoints) & fixed)
            if solved is None:
                inconsistent += 1
                continue
            offset, kernel = solved
            nullities[len(kernel)] += 1
            if len(kernel) > nullity_cap:
                skipped += 1
                continue
            first = base ^ combine(columns, offset)
            basis = [combine(columns, vector) for vector in kernel]
            for mask in affine_words(first, basis):
                assert mask & fixed == endpoints
                enumerated += 1
                if mask.bit_count() <= budget:
                    masks.add(mask)
    return masks, {
        "dimension": len(columns), "short_intervals": intervals,
        "inconsistent": inconsistent, "consistent_priced": sum(nullities.values()) - skipped,
        "skipped_above_nullity_cap": skipped, "consistent_nullities": dict(sorted(nullities.items())),
        "enumerated_before_weight_and_deduplication": enumerated,
        "distinct_affordable_masks": len(masks),
    }


def native_lifts(masks, n, p, omega, budget, sign_cap):
    """The single global cap counts fully signed words tested against the prime."""
    words = []
    trials = 0
    for mask in sorted(masks):
        parity = [(mask >> j) & 1 for j in range(n)]
        odd_sites = [j for j, bit in enumerate(parity) if bit]
        for magnitudes in magnitude_words(parity, budget):
            for signs in product((-1, 1), repeat=len(odd_sites)):
                if trials >= sign_cap:
                    return words, trials, False
                word = magnitudes.copy()
                for j, sign in zip(odd_sites, signs, strict=True):
                    word[j] *= sign
                trials += 1
                assert energy(word) <= budget
                if any(word) and evaluate(word, omega, p) == 0:
                    words.append(word)
    return words, trials, True


def run(n, p, omega, budget, nullity_cap, sign_cap, executable="fplll", timeout=12):
    if min(budget, nullity_cap, sign_cap) < 0:
        raise ValueError("the energy, nullity and sign caps must be nonnegative")
    started = perf_counter()
    source = acquire_source(n, p, omega, executable, timeout)
    result = {
        "n": n, "p": p, "omega": omega, "budget": budget,
        "nullity_cap": nullity_cap, "sign_cap": sign_cap,
        "acquisition": {
            "status": source["status"], "seconds": round(perf_counter() - started, 3),
            "selection": "deformed lower-degree trajectory with a native mod-eight readout",
            "scale_trials": source["scale_trials"],
        },
    }
    if "source_relative_norm_support" not in source:
        return {**result, "status": "source search ended without a verified readout"}
    result["acquisition"]["source_energy"] = source["source_energy"]
    result["acquisition"]["winning_scale"] = source["winning_scale"]
    anchor = [0] * (n // 2)
    for j, coefficient in source["source_relative_norm_support"]:
        anchor[j] = coefficient
    assert evaluate(anchor, omega * omega % p, p) == 0
    v = valuation(anchor)
    if v >= n // 2:
        return {**result, "valuation": v, "status": "source valuation excludes a native minimum"}

    started = perf_counter()
    masks = set()
    charts = []
    for base, direction in parity_charts(anchor):
        found, stats = price_intervals(base, list(direction.values()), n, v, budget, nullity_cap)
        masks.update(found)
        charts.append(stats)
    words, trials, signs_complete = native_lifts(masks, n, p, omega, budget, sign_cap)
    complete = signs_complete and all(c["skipped_above_nullity_cap"] == 0 for c in charts)
    return {
        **result,
        "status": "complete on short intervals of the acquired chart" if complete else "capped",
        "valuation": v, "charts": charts, "distinct_affordable_masks": len(masks),
        "mask_supports": [[j for j in range(n) if mask >> j & 1] for mask in sorted(masks)],
        "signed_words_tested": trials, "sign_search_complete": signs_complete,
        "verified_native_words": [[[j, x] for j, x in enumerate(word) if x] for word in words],
        "least_verified_energy": min(map(energy, words), default=None),
        "interval_and_sign_seconds": round(perf_counter() - started, 3),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=128)
    parser.add_argument("--p", type=int, default=6394600193)
    parser.add_argument("--omega", type=int, default=2277866849)
    parser.add_argument("--budget", type=int, default=5)
    parser.add_argument("--nullity-cap", type=int, default=12)
    parser.add_argument("--sign-cap", type=int, default=100000)
    parser.add_argument("--fplll", default="fplll")
    parser.add_argument("--timeout", type=float, default=12)
    args = parser.parse_args()
    print(json.dumps(run(args.n, args.p, args.omega, args.budget, args.nullity_cap,
                         args.sign_cap, args.fplll, args.timeout), indent=2))
