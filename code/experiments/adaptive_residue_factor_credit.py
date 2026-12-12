"""Adaptively price conditional divisor credit on a balanced native tape."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations
from math import ceil, comb, isqrt, prod

from balanced_overlap_moments import chart_fit, written_charts
from balanced_residue_power_envelope import left_allocations, word_records
from congruence_dither_anchors import SplitBall, energy
from flint import fmpq
from overflow_regression_cuts import first_overflow
from scipy.optimize import linprog


def weighted_rows(weights, prime, grade, width, degree):
    scale, live, edges, _, _ = first_overflow(weights, prime, grade, width)
    marginal = defaultdict(fmpq) if degree else Counter()
    if degree:
        layer = max(range(1, len(live)), key=lambda i: len(live[i]))
        charts, graph, _ = written_charts(edges, layer, prime, scale, (grade + 1) // 2)
        for rows in charts.values():
            fit, total = chart_fit(rows, degree, grade)
            if total:
                for word, _, gap in rows:
                    weight = fit(word, gap)
                    if weight:
                        for left, _ in graph[word][0]:
                            marginal[left] += weight
        for word, (splits, gaps) in graph.items():
            ell = sum(marginal[left] * marginal[right] for left, right in splits)
            for delta in gaps:
                yield word, delta, ell**2
        return
    records = list(word_records(edges, prime, scale))
    places = [(2 * isqrt(grade) + 1) ** i for i in range(len(weights))]
    for word, raws in records:
        for left in left_allocations(word, (grade + 1) // 2, places):
            marginal[left] += len(raws)
    for word, raws in records:
        pack = sum(a * p for a, p in zip(word, places))
        ell = sum(
            marginal[left] * marginal[pack - left]
            for left in left_allocations(word, (grade + 1) // 2, places)
        )
        for raw in raws:
            yield word, raw, ell**2


def pass_mask(delta, primes):
    return sum(1 << j for j, p in enumerate(primes) if delta % p == 0)


def certified_cover(primes, available, fixed_product, height, conditional_miss):
    """Pick a candidate with small LP cost, then verify it over the finite bank."""
    masks = range(1 << len(available))
    missing = [
        [int(not (m >> i & 1)) for i in range(len(available))]
        for m in masks
        if fixed_product
        * prod(primes[j] for i, j in enumerate(available) if m >> i & 1)
        <= height
    ]
    assert missing and all(any(row) for row in missing)
    outer = sum(conditional_miss.values())
    if not outer:
        result = [fmpq(1)] * len(available)
    else:
        values = [float(conditional_miss[j] / outer) for j in available]
        proposal = linprog(
            values,
            A_ub=[[-x for x in row] for row in missing],
            b_ub=[-1] * len(missing),
            bounds=(0, 1),
            method="highs",
        )
        assert proposal.success
        result = [fmpq(ceil(max(0.0, float(x)) * 65536), 65536) for x in proposal.x]
        correction = min(sum(a * b for a, b in zip(row, result)) for row in missing)
        assert correction > 0
        result = [min(fmpq(1), x / correction) for x in result]
    assert all(sum(a * b for a, b in zip(row, result)) >= 1 for row in missing)
    total = sum(conditional_miss[j] * x for j, x in zip(available, result))
    return total, tuple((j, x) for j, x in zip(available, result) if x)


def decimal(value):
    return f"{float(value):.9g}"


def fit_cut(primes, observations, height, budget, weighted=True):
    masks = defaultdict(fmpq)
    for _, mask, weight in observations:
        masks[mask] += weight
    made = {}
    n = len(primes)

    def price(required):
        if required not in made:
            made[required] = sum(
                weight for mask, weight in masks.items() if mask & required == required
            )
        return made[required]

    active = 0
    visits = []
    while active.bit_count() < budget:
        mass = price(active)
        assert mass > 0
        next_mass = {
            j: price(active | (1 << j)) for j in range(n) if not active >> j & 1
        }
        implicit = active | sum(1 << j for j, w in next_mass.items() if w == mass)
        fixed = prod(p for j, p in enumerate(primes) if implicit >> j & 1)
        depth = active.bit_count()
        active_prime_values = tuple(p for j, p in enumerate(primes) if active >> j & 1)
        visits.append((depth, active_prime_values, implicit.bit_count() - depth))
        if fixed > height:
            return active, (), mass, visits, len(made), False
        remaining = [j for j in next_mass if not implicit >> j & 1]
        assert remaining
        limit, r = fixed, 0
        for j in remaining:
            if limit * primes[j] > height:
                break
            limit *= primes[j]
            r += 1
        rho = fmpq(r, len(remaining))
        average = sum((next_mass[j] for j in remaining), fmpq(0)) / len(remaining)
        misses = {j: mass - next_mass[j] for j in remaining}
        if weighted:
            debt, support = certified_cover(primes, remaining, fixed, height, misses)
        else:
            divisor = len(remaining) - r
            support = tuple((j, fmpq(1, divisor)) for j in remaining)
            debt = sum(misses.values()) / divisor
        if debt < mass:
            return (
                active,
                support,
                mass - debt,
                visits,
                len(made),
                average <= rho * mass,
            )
        if average > rho * mass:
            # Rounded numerical choice did not recover the simple mean certificate.
            divisor = len(remaining) - r
            support = tuple((j, fmpq(1, divisor)) for j in remaining)
            return (
                active,
                support,
                (average - rho * mass) / (1 - rho),
                visits,
                len(made),
                False,
            )
        j = min(remaining, key=lambda j: (next_mass[j], primes[j]))
        assert next_mass[j] <= rho * mass
        if not next_mass[j]:
            return active | (1 << j), (), fmpq(0), visits, len(made), False
        active |= 1 << j
    return None, (), fmpq(0), visits, len(made), False


def descend(observations, active, support):
    table = [
        (
            word,
            weight * (1 - sum(c for j, c in support if not mask >> j & 1)),
        )
        for word, mask, weight in observations
        if mask & active == active
    ]
    assert sum(w for _, w in table) > 0
    length = len(table[0][0])
    prefix = ()
    prices = 0
    for i in range(length):
        choices = defaultdict(fmpq)
        for word, weight in table:
            choices[word[i]] += weight
        digit = max(choices, key=choices.get)
        assert choices[digit] > 0
        prices += len(choices)
        table = [(w, v) for w, v in table if w[i] == digit]
        prefix += (digit,)
    return prefix, prices


def replay(n, prime, root, grade, width, degree, mark, budget, primes):
    weights = tuple(
        (pow(root, i, prime) + prime // 2) % prime - prime // 2 for i in range(n)
    )
    rows = list(weighted_rows(weights, prime, grade, width, degree))
    height = max(abs(delta) for _, delta, _ in rows)
    assert prod(primes) > height
    observations = [(w, pass_mask(d, primes), v) for w, d, v in rows if v]
    buckets = defaultdict(list)
    for record in observations:
        buckets[record[0][:mark]].append(record)
    best = None
    charges = 0
    successes = 0
    selective = 0
    for key, local in sorted(buckets.items()):
        witness = fit_cut(primes, local, height, budget)
        active, support, mass, visits, queries, beats_mean = witness
        charges += queries
        if mass:
            successes += 1
            selective += beats_mean
            value = (
                active.bit_count() + bool(support),
                -mass / sum(v for _, _, v in local),
            )
            if best is None or value < best[0]:
                best = value, key, witness
    assert best is not None
    _, key, witness = best
    active, support, mass, visits, query_count, beats_mean = witness
    chosen = buckets[key]
    sampled, prefix_queries = descend(chosen, active, support)
    assert energy(sampled) == grade
    assert sum(a * b for a, b in zip(sampled, weights)) % prime == 0
    native = {v for v in SplitBall(prime, weights, grade).fiber(0, grade) if any(v)}
    assert sampled in native and all(energy(v) == grade for v in native)
    active_values = tuple(p for j, p in enumerate(primes) if active >> j & 1)
    support_values = tuple((primes[j], str(c)) for j, c in support)
    active_profit = max(
        (m for _, z, m in chosen if z == (1 << len(primes)) - 1),
        default=0,
    )
    print(
        f"p={prime} B={grade} fit={degree} physical records={len(rows)} H={height} "
        f"mark bins={len(buckets)} successful={successes} paid moment terms={charges} "
        f"weighted-only successes={selective} chosen beats mean={beats_mean} "
        f"chosen bin={key} schedule={visits} active={active_values} "
        f"remaining weights={support_values} selected terms={query_count} "
        f"prefix prices={prefix_queries} native checked={len(native)} "
        f"count witness={decimal(mass)}",
        flush=True,
    )
    if active_profit:
        natively = sum(
            v for w, mask, v in chosen if w in native and mask == (1 << len(primes)) - 1
        )
        active_mass = sum(v for _, m, v in chosen if m & active == active)
        print(
            f"chosen condition true purity {decimal(natively / active_mass)}, "
            f"witness lower purity {decimal(mass / active_mass)}",
            flush=True,
        )


def physical_moment_guard():
    n, prime, root, degree = 16, 65537, 2, 3
    bank = (3, 5, 7, 11, 13, 17)
    assert pow(root, n, prime) == prime - 1
    limit = 1 << (n - 1)
    mismatch = range(-limit, limit, 2)
    original = Counter({d: 1 for d in mismatch})
    refactored = original.copy()
    del refactored[0]
    groups = defaultdict(list)
    for d in mismatch:
        if d:
            groups[pass_mask(d, bank)].append(d)
    for mask, possible in groups.items():
        s = mask.bit_count()
        if s > degree:
            continue
        c = (-1) ** (degree - s) * comb(len(bank) - s - 1, degree - s)
        if c < 0:
            assert len(possible) >= -c
            for d in possible[:-c]:
                refactored[d] -= 1
        else:
            refactored[possible[0]] += c
    assert min(refactored.values()) >= 0 and not refactored[0]
    scans = 0
    original_masks = Counter()
    alternate_masks = Counter()
    for d in mismatch:
        native_index = (d + limit) // 2
        word = tuple(2 * (native_index >> i & 1) - 1 for i in range(n - 1)) + (2,)
        assert energy(word) == 19
        assert (sum(value * 2**i for i, value in enumerate(word)) % prime == 0) == (
            d == 0
        )
        mask = pass_mask(d, bank)
        original_masks[mask] += original[d]
        alternate_masks[mask] += refactored[d]
    for size in range(degree + 1):
        for indices in combinations(range(len(bank)), size):
            target = sum(1 << i for i in indices)
            scans += 1
            assert sum(
                w for mask, w in original_masks.items() if mask & target == target
            ) == sum(
                w for mask, w in alternate_masks.items() if mask & target == target
            )
    target = (1 << (degree + 1)) - 1
    assert sum(
        w for mask, w in original_masks.items() if mask & target == target
    ) == 1 + sum(w for mask, w in alternate_masks.items() if mask & target == target)
    print(
        f"Physical guard: p={prime}, B=19, {len(original)} grade words, "
        f"all {scans} degree-{degree} terms agree with no-native alternative."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fixture", choices=("1153", "4993", "641", "47809"), default="1153"
    )
    parser.add_argument("--degree", type=int, default=0)
    parser.add_argument("--mark", type=int, default=0)
    parser.add_argument("--budget", type=int, default=5)
    parser.add_argument("--bank", type=int, nargs="+", default=(2, 3, 5, 7, 11, 13, 17))
    parser.add_argument("--physical-guard", action="store_true")
    args = parser.parse_args()
    fixtures = {
        "1153": (16, 1153, 194, 4, 24),
        "4993": (16, 4993, 469, 4, 32),
        "641": (16, 641, 160, 4, 100),
        "47809": (16, 47809, 21588, 8, 500),
    }
    assert list(args.bank) == sorted(set(args.bank))
    assert all(p > 1 and all(p % d for d in range(2, isqrt(p) + 1)) for p in args.bank)
    if args.physical_guard:
        physical_moment_guard()
    else:
        replay(*fixtures[args.fixture], args.degree, args.mark, args.budget, args.bank)
