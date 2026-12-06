"""Fit a physical witness with a bounded signed guard using one prime at a time."""

import argparse
from collections import Counter
from functools import cache

from congruence_dither_anchors import SplitBall, energy
from flint import fmpz
from overflow_physical_polynomial_source import (
    MarkedMoments,
    fit_vector,
    physical_dictionary,
    source_gram,
)
from overflow_regression_cuts import first_overflow
from targeted_polynomial_prefix import (
    candidate_charts,
    chart_suffixes,
    compile_marker,
    positive_direction,
    price_prefix,
)


@cache
def prime_bank(height):
    product = 1
    primes = []
    candidate = 2
    while product <= height:
        if fmpz(candidate).is_prime():
            primes.append(candidate)
            product *= candidate
        candidate += 1
    retained = []
    for ell in primes:
        if product // ell > height:
            product //= ell
        else:
            retained.append(ell)
    return tuple(retained)


def tagged_layer(
    backend, arcs, states, site, modulus, work, reverse=False, raw_sign=1, bridge=None
):
    output = {}
    for source, dest, digit, error in arcs:
        if bridge is not None and source != bridge:
            continue
        if reverse:
            source, dest = dest, source
        shift = error * raw_sign
        for tag, marks in states.get(source, {}).items():
            move = (tag + shift) % modulus
            bucket = output.setdefault(dest, {}).setdefault(move, {})
            backend.add_arc(bucket, marks, site, digit, shift)
            work["modular_arc_updates"] += 1
    return output


def tagged_side(backend, edges, middle, modulus, work, terminal=None):
    initial = (0, 0) if terminal is None else terminal
    table = {initial: {0: backend.origin()}}
    sites = range(middle) if terminal is None else range(len(edges) - 1, middle - 1, -1)
    for site in sites:
        backwards = terminal is not None
        table = tagged_layer(
            backend,
            edges[site],
            table,
            site,
            modulus,
            work,
            reverse=backwards,
            raw_sign=-1 if backwards else 1,
        )
    return table


def residue_factors(backend, left, right, middle, target, modulus, work):
    factors = []
    for tag, data in left.items():
        other = right.get((tag - target) % modulus)
        if other is not None:
            work["compatible_modular_pairs"] += 1
            factors.append(backend.join(data, other, middle, target))
    return factors


def readout(backend, edges, layer, bridge, terminal, target, bank, marker, score, work):
    n = len(edges)
    ordinary = chart_suffixes(backend, edges, layer, bridge, terminal, marker, work)
    modular = {}
    for modulus in bank:
        tagged = [None] * (n + 1)
        tagged[n] = {terminal: {0: backend.origin()}}
        for site in range(n - 1, -1, -1):
            tagged[site] = tagged_layer(
                backend,
                edges[site],
                tagged[site + 1],
                site,
                modulus,
                work,
                reverse=True,
                bridge=bridge if site == layer else None,
            )
        modular[modulus] = tagged

    def price(site, node, prefix, shift):
        base = price_prefix(
            backend, marker, ordinary[site].get(node, {}), prefix, shift
        )
        total = -(len(bank) - 1) * base
        for ell, tape in modular.items():
            row = tape[site].get(node, {}).get(-shift % ell, {})
            total += price_prefix(backend, marker, row, prefix, shift)
        return total

    node, prefix, shift = (0, 0), (), -target
    assert price(0, node, prefix, shift) == score
    for site, arcs in enumerate(edges):
        choices = []
        for src, dest, digit, delta in arcs:
            if src != node or dest not in ordinary[site + 1]:
                continue
            if site == layer and src != bridge:
                continue
            extended, reading = prefix + (digit,), shift + delta
            work["prefix_prices"] += 1
            choices.append(
                (price(site + 1, dest, extended, reading), dest, extended, reading)
            )
        assert sum(item[0] for item in choices) == score
        score, node, prefix, shift = max(choices)
        assert score > 0
    assert shift == 0 and node == terminal
    return prefix


def replay(n, prime, root, grade, cap, physical_degree):
    weights = tuple(
        (pow(root, i, prime) + prime // 2) % prime - prime // 2 for i in range(n)
    )
    scale, live, raw, _, width = first_overflow(weights, prime, grade, cap)
    layer = max(range(1, n), key=lambda i: len(live[i]))
    stats = Counter()
    edges, candidates = candidate_charts(
        raw, live, prime, scale, layer, stats, include_height=True
    )
    backend = MarkedMoments(2 * physical_degree, 2)
    dictionary = physical_dictionary(n, physical_degree)
    ordinary_left = backend.side(edges, layer, stats)
    ordinary_right, tagged_left, tagged_right = {}, {}, {}
    result = None
    for _, terminal, bridge, target, height in candidates:
        if terminal not in ordinary_right:
            ordinary_right[terminal] = backend.side(edges, layer, stats, terminal)
        base = backend.join(
            ordinary_left[bridge], ordinary_right[terminal][bridge], layer, target
        )
        bank = prime_bank(height)
        factors = []
        for ell in bank:
            if ell not in tagged_left:
                tagged_left[ell] = tagged_side(backend, edges, layer, ell, stats)
            if (terminal, ell) not in tagged_right:
                tagged_right[terminal, ell] = tagged_side(
                    backend, edges, layer, ell, stats, terminal
                )
            factors.extend(
                residue_factors(
                    backend,
                    tagged_left[ell][bridge],
                    tagged_right[terminal, ell][bridge],
                    layer,
                    target,
                    ell,
                    stats,
                )
            )

        bank_size = len(bank)
        finite_factors = tuple(factors)

        @cache
        def loss(mark, k, use=finite_factors, full=base, size=bank_size):
            return (size - 1) * full(mark, k) - sum(sub(mark, k) for sub in use)

        stats["chart_fits"] += 1
        features, residual, cost = fit_vector(loss, n, 1, dictionary, grade, stats)
        score = -cost
        if score <= 0:
            gram = source_gram(loss, features)
            direction = positive_direction(-(residual * gram * residual.transpose()))
            if direction is None:
                continue
            residual = direction * residual
            score = -(residual * gram * residual.transpose())[0, 0] / grade
            stats["directional_certificates"] += 1
        assert score > 0
        marker = compile_marker(features, residual, grade, ((0, 1),))
        assert (
            sum(-value * loss(mark, k) for (mark, k), value in marker.items()) == score
        )
        result = readout(
            backend, edges, layer, bridge, terminal, target, bank, marker, score, stats
        )
        print(
            f"winning bank={bank}, certified chart height={height}, score={float(score):.9g}"
        )
        break

    truth = {f for f in SplitBall(prime, weights, grade).fiber(0, grade) if any(f)}
    assert all(energy(f) == grade for f in truth)
    if result is not None:
        assert result in truth
    print(
        f"p={prime}, grade={grade}, width={width}, physical_degree={physical_degree}, "
        f"witness={result}, audited words={len(truth)}, work={dict(stats)}",
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--medium", action="store_true")
    parser.add_argument("--physical-degree", type=int, default=1)
    args = parser.parse_args()
    if args.physical_degree < 1:
        parser.error("physical degree must be positive")
    cases = (
        ((16, 47809, 21588, 8, 500),)
        if args.medium
        else ((8, 337, 191, 6, 45), (16, 641, 160, 4, 100))
    )
    for fixture in cases:
        replay(*fixture, args.physical_degree)
